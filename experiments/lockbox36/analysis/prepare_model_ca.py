#!/usr/bin/env python3
"""Convert the sealed Lockbox model panel to compact, hashed C-alpha arrays."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
from pathlib import Path

import mdtraj as md
import numpy as np


EXPECTED = {
    "confrover": {"frames": 100, "ordered": True},
    "mdgen": {"frames": 2000, "ordered": True},
    "biokinema": {"frames": 101, "ordered": True},
    "bioemu": {"frames": 250, "ordered": False},
}


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def require_one(paths, label: str) -> Path:
    paths = list(paths)
    if len(paths) != 1:
        raise ValueError(f"{label}: expected one file, found {len(paths)}")
    return paths[0]


def load_xtc_ca(xtc: Path, top_path: Path, expected_length: int) -> np.ndarray:
    top = md.load_topology(str(top_path))
    ca = top.select("protein and name CA")
    if len(ca) != expected_length:
        raise ValueError(f"{xtc}: CA count {len(ca)} != expected {expected_length}")
    traj = md.load(str(xtc), top=str(top_path), atom_indices=ca)
    return np.asarray(traj.xyz, dtype=np.float32) * 10.0


def load_model(model: str, candidate: str, output_root: Path, expected_length: int) -> tuple[np.ndarray, dict]:
    root = output_root / model / candidate
    if model == "confrover":
        xtc = require_one(root.rglob(f"{candidate}_sample0.xtc"), "ConfRover XTC")
        pdb = require_one(root.rglob(f"{candidate}_sample0.pdb"), "ConfRover topology")
        return load_xtc_ca(xtc, pdb, expected_length), {"source_files": [str(xtc), str(pdb)]}
    if model == "mdgen":
        xtc, pdb = root / f"{candidate}.xtc", root / f"{candidate}.pdb"
        return load_xtc_ca(xtc, pdb, expected_length), {"source_files": [str(xtc), str(pdb)]}
    if model == "bioemu":
        batches = []
        source_files = []
        expected_start = 0
        pattern = re.compile(r"batch_(\d+)_(\d+)\.npz$")
        indexed = []
        for path in root.glob("batch_*.npz"):
            match = pattern.match(path.name)
            if not match:
                raise ValueError(f"unparseable BioEmu batch name: {path}")
            indexed.append((int(match.group(1)), int(match.group(2)), path))
        for start, end, path in sorted(indexed):
            if start != expected_start or end <= start:
                raise ValueError(
                    f"{candidate}: BioEmu batches are not a contiguous partition at {path.name}"
                )
            with np.load(path, allow_pickle=False) as payload:
                pos = np.asarray(payload["pos"], dtype=np.float32)
                sequence = str(payload["sequence"])
            if pos.shape != (end - start, expected_length, 3):
                raise ValueError(f"{candidate}: {path.name} shape {pos.shape}")
            if len(sequence) != expected_length:
                raise ValueError(f"{candidate}: BioEmu sequence length {len(sequence)}")
            batches.append(pos)
            source_files.append(str(path))
            expected_start = end
        if expected_start != 250:
            raise ValueError(f"{candidate}: BioEmu batch coverage ends at {expected_start}, not 250")
        return np.concatenate(batches, axis=0) * 10.0, {
            "source_files": source_files,
            "source_representation": "verified contiguous BioEmu NPZ batches",
        }
    if model == "biokinema":
        base = require_one(root.rglob("start_00_pred_coordinates.npy"), "BioKinema coordinates")
        tokatom = np.load(base.with_name("start_00_atom_to_tokatom_idx.npy"))
        token = np.load(base.with_name("start_00_atom_to_token_idx.npy"))
        ca_atoms = np.flatnonzero(tokatom == 1)
        ca_tokens = token[ca_atoms]
        if len(ca_atoms) != expected_length or not np.array_equal(ca_tokens, np.arange(expected_length)):
            raise ValueError(f"{candidate}: BioKinema CA token map is not one-to-one and ordered")
        raw = np.load(base, mmap_mode="r")
        if raw.ndim != 4 or raw.shape[1] != 5:
            raise ValueError(f"{candidate}: unexpected BioKinema shape {raw.shape}")
        # Keep every trajectory. Scientific scoring uses sample 0 as the primary convention
        # and reports all five as a pre-specified sample sensitivity.
        arr = np.asarray(raw[:, :, ca_atoms, :], dtype=np.float32).transpose(1, 0, 2, 3)
        return arr, {
            "source_files": [str(base), str(base.with_name("start_00_atom_to_tokatom_idx.npy")),
                             str(base.with_name("start_00_atom_to_token_idx.npy"))],
            "primary_sample_index": 0,
            "samples_retained": 5,
        }
    raise KeyError(model)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--panel-root", type=Path, required=True)
    parser.add_argument("--input-manifest", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    panel_marker = args.panel_root / "model_panel.complete.json"
    panel = json.loads(panel_marker.read_text(encoding="utf-8"))
    if panel.get("cells_accounted") != 144 or panel.get("scientific_metrics_computed") is not False:
        raise SystemExit("model panel is not the sealed pre-scoring 144-cell panel")
    input_data = json.loads(args.input_manifest.read_text(encoding="utf-8"))
    items = {row["candidate_id"]: row for row in input_data["items"]}
    statuses = {(row["model"], row["candidate_id"]): row["status"] for row in panel["cells"]}

    args.out.mkdir(parents=True, exist_ok=True)
    records = []
    for model in EXPECTED:
        model_out = args.out / model
        model_out.mkdir(exist_ok=True)
        for candidate in sorted(items):
            status = statuses[(model, candidate)]
            if status != "verified":
                records.append({"model": model, "candidate_id": candidate, "status": status})
                continue
            arr, provenance = load_model(
                model, candidate, args.panel_root / "outputs", int(items[candidate]["model_length"])
            )
            expected_frames = EXPECTED[model]["frames"]
            expected_shape = ((5, expected_frames, items[candidate]["model_length"], 3)
                              if model == "biokinema"
                              else (expected_frames, items[candidate]["model_length"], 3))
            if arr.shape != expected_shape:
                raise ValueError(f"{model}/{candidate}: shape {arr.shape} != {expected_shape}")
            if not np.isfinite(arr).all():
                raise ValueError(f"{model}/{candidate}: non-finite coordinates")
            output = model_out / f"{candidate}.npy"
            tmp = output.with_suffix(".npy.tmp")
            with tmp.open("wb") as handle:
                np.save(handle, arr, allow_pickle=False)
            os.replace(tmp, output)
            records.append({
                "model": model,
                "candidate_id": candidate,
                "status": "verified",
                "path": str(output),
                "shape": list(arr.shape),
                "bytes": output.stat().st_size,
                "sha256": sha256(output),
                **provenance,
            })
            print(f"PREPARED {model}/{candidate} {arr.shape}", flush=True)

    verified = sum(row["status"] == "verified" for row in records)
    failed = [row for row in records if row["status"] != "verified"]
    if len(records) != 144 or verified != 140 or len(failed) != 4:
        raise SystemExit(f"coverage mismatch records={len(records)} verified={verified} failed={len(failed)}")
    expected_failures = {("biokinema", x) for x in ("27AH_1", "9N2Y_1", "9RAA_1", "9VKD_1")}
    actual_failures = {(row["model"], row["candidate_id"]) for row in failed}
    if actual_failures != expected_failures:
        raise SystemExit(f"unexpected technical failures: {actual_failures}")

    marker = {
        "schema_version": "lockbox36-model-ca-v1",
        "status": "PASS",
        "source_panel_marker_sha256": sha256(panel_marker),
        "cells_expected": 144,
        "cells_verified": verified,
        "cells_technical_failure": len(failed),
        "scientific_metrics_computed": False,
        "coordinates": "C-alpha angstrom",
        "records": records,
    }
    marker_path = args.out / "model_ca.complete.json"
    marker_path.write_text(json.dumps(marker, indent=2) + "\n", encoding="utf-8", newline="\n")
    print(f"MODEL_CA_COMPLETE {marker_path}")


if __name__ == "__main__":
    main()
