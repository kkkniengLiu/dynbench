#!/usr/bin/env python3
"""Verify model output structure without computing scientific metrics."""

from __future__ import annotations

import argparse
import hashlib
import json
import re
from pathlib import Path

import numpy as np


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def finite(array: np.ndarray, label: str) -> None:
    if array.size == 0 or not np.isfinite(array).all():
        raise ValueError(f"{label}: empty or non-finite coordinates")


def load_xtc(xtc: Path, pdb: Path):
    import mdtraj  # type: ignore
    trajectory = mdtraj.load(str(xtc), top=str(pdb))
    finite(trajectory.xyz, str(xtc))
    return trajectory


def require_single(paths: list[Path], label: str) -> Path:
    if len(paths) != 1:
        raise SystemExit(f"{label}: expected one file, found {len(paths)}")
    return paths[0]


def read_a3m(path: Path) -> tuple[str, int]:
    lines = [line.strip() for line in path.read_text(encoding="utf-8", errors="strict").splitlines() if line.strip()]
    sequences = [line for line in lines if not line.startswith(">")]
    if not sequences:
        raise SystemExit(f"empty A3M: {path}")
    normalized = [sequence.replace("-", "").upper() for sequence in sequences]
    return normalized[0], len(set(normalized))


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--model", choices=("confrover", "mdgen", "biokinema", "bioemu"), required=True)
    parser.add_argument("--candidate", required=True)
    parser.add_argument("--model-length", type=int, required=True)
    parser.add_argument("--model-sequence", required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if len(args.model_sequence) != args.model_length:
        raise SystemExit(
            f"model sequence length mismatch: sequence={len(args.model_sequence)}, expected={args.model_length}"
        )

    files: list[Path] = []
    observed: dict[str, object] = {}
    if args.model == "confrover":
        xtc = require_single(list(args.output.rglob(f"{args.candidate}_sample0.xtc")), "ConfRover XTC")
        pdb = require_single(list(args.output.rglob(f"{args.candidate}_sample0.pdb")), "ConfRover topology")
        trajectory = load_xtc(xtc, pdb)
        ca_atoms = trajectory.topology.select("name CA")
        if trajectory.n_frames != 100 or len(ca_atoms) != args.model_length:
            raise SystemExit(
                f"ConfRover shape mismatch: frames={trajectory.n_frames}, "
                f"atoms={trajectory.n_atoms}, CA={len(ca_atoms)}"
            )
        files = [xtc, pdb]
        observed = {
            "frames": 100, "atoms": trajectory.n_atoms, "ca_atoms": len(ca_atoms),
            "residues": args.model_length, "effective_frame_dt_ns": 1.0,
        }
    elif args.model == "mdgen":
        xtc = args.output / f"{args.candidate}.xtc"
        pdb = args.output / f"{args.candidate}.pdb"
        trajectory = load_xtc(xtc, pdb)
        ca_atoms = trajectory.topology.select("name CA")
        if trajectory.n_frames != 2000 or len(ca_atoms) != args.model_length:
            raise SystemExit(
                f"MDGen shape mismatch: frames={trajectory.n_frames}, "
                f"atoms={trajectory.n_atoms}, CA={len(ca_atoms)}"
            )
        files = [xtc, pdb]
        observed = {
            "native_frames": 2000, "atoms": trajectory.n_atoms, "ca_atoms": len(ca_atoms),
            "residues": args.model_length, "native_frame_dt_ns": 0.05, "score_stride": 20,
        }
    elif args.model == "biokinema":
        paths = sorted(args.output.rglob("*_pred_coordinates.npy"))
        coordinates = require_single(paths, "BioKinema coordinates")
        array = np.load(coordinates, allow_pickle=False)
        finite(array, str(coordinates))
        if array.ndim != 4 or array.shape[0] != 101 or array.shape[1] != 5 or array.shape[3] != 3:
            raise SystemExit(f"BioKinema frozen output shape mismatch: {array.shape}")
        token_map = require_single(
            sorted(args.output.rglob("*_atom_to_token_idx.npy")), "BioKinema atom-to-token map"
        )
        atom_to_token = np.load(token_map, allow_pickle=False)
        expected_tokens = np.arange(args.model_length)
        if (
            atom_to_token.ndim != 1
            or atom_to_token.shape[0] != array.shape[2]
            or not np.array_equal(np.unique(atom_to_token), expected_tokens)
        ):
            raise SystemExit(
                f"BioKinema residue mapping mismatch: coordinates={array.shape}, "
                f"mapping={atom_to_token.shape}, unique_tokens={len(np.unique(atom_to_token))}"
            )
        msa_depth_files = sorted(args.output.rglob("non_pairing.a3m"))
        msa_file = require_single(msa_depth_files, "BioKinema final non-pairing A3M")
        query, msa_depth = read_a3m(msa_file)
        query_matched = query == args.model_sequence.upper()
        log_file = args.output / "logs" / f"{args.candidate}.log"
        if not log_file.is_file():
            raise SystemExit(f"BioKinema inference log is missing: {log_file}")
        logged_depths = [int(value) for value in re.findall(r"\bN_msa\s+(\d+)\b", log_file.read_text(
            encoding="utf-8", errors="replace"
        ))]
        logged_msa_depth = logged_depths[-1] if logged_depths else 0
        if not query_matched or msa_depth < 2 or logged_msa_depth < 2:
            raise SystemExit(
                "BioKinema intended MSA not verified: "
                f"query_matched={query_matched}, unique_a3m_depth={msa_depth}, "
                f"logged_depth={logged_msa_depth}"
            )
        files = [coordinates, token_map, msa_file, log_file]
        observed = {
            "frames": 101, "samples": 5, "atoms": int(array.shape[2]),
            "residues": args.model_length, "native_frame_dt_ns": 10.0,
            "msa_depth": logged_msa_depth, "unique_a3m_depth": msa_depth,
            "msa_query_matched": True,
        }
    else:
        xtc = args.output / "samples.xtc"
        pdb = args.output / "topology.pdb"
        trajectory = load_xtc(xtc, pdb)
        ca_atoms = trajectory.topology.select("name CA")
        if trajectory.n_frames > 250 or trajectory.n_frames < 1 or len(ca_atoms) != args.model_length:
            raise SystemExit(
                f"BioEmu filtered sample shape mismatch: frames={trajectory.n_frames}, "
                f"atoms={trajectory.n_atoms}, CA={len(ca_atoms)}"
            )
        files = [xtc, pdb]
        observed = {
            "samples_after_frozen_filter": trajectory.n_frames, "requested_samples": 250,
            "atoms": trajectory.n_atoms, "ca_atoms": len(ca_atoms),
            "residues": args.model_length, "time_semantics": "unordered",
        }

    payload = {
        "schema_version": "lockbox36-technical-output-v1",
        "model": args.model,
        "candidate_id": args.candidate,
        "scientific_metrics_computed": False,
        "observed": observed,
        "files": [{"path": str(path), "bytes": path.stat().st_size, "sha256": sha256(path)} for path in files],
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8", newline="\n")
    print(f"TECHNICAL OUTPUT VERIFIED: {args.model} {args.candidate}")


if __name__ == "__main__":
    main()
