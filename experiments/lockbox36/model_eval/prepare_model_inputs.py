#!/usr/bin/env python3
"""Derive model-specific inputs from the frozen Lockbox structures."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import shutil
from pathlib import Path

import numpy as np


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def write_json(path: Path, payload: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8", newline="\n")


def confrover_pdb(source: Path, output: Path, expected_sequence: str) -> None:
    import mdtraj  # type: ignore

    trajectory = mdtraj.load_pdb(str(source))
    residues = list(trajectory.topology.residues)
    observed = "".join((residue.code or "X").upper() for residue in residues)
    if trajectory.n_frames != 1 or len(residues) != len(expected_sequence) or observed != expected_sequence:
        raise ValueError(f"{source}: ConfRover topology does not match the frozen sequence")
    source_xyz = trajectory.xyz.copy()
    atom_names = [atom.name for atom in trajectory.topology.atoms]
    for index, residue in enumerate(residues, start=1):
        residue.resSeq = index
    trajectory.save_pdb(str(output))

    reloaded = mdtraj.load_pdb(str(output))
    reloaded_residues = list(reloaded.topology.residues)
    if [residue.resSeq for residue in reloaded_residues] != list(range(1, len(residues) + 1)):
        raise ValueError(f"{output}: ConfRover residue renumbering failed")
    if [atom.name for atom in reloaded.topology.atoms] != atom_names:
        raise ValueError(f"{output}: ConfRover adapter changed atom identity or order")
    if not np.allclose(reloaded.xyz, source_xyz, rtol=0.0, atol=1e-6):
        raise ValueError(f"{output}: ConfRover adapter changed coordinates")


def mdgen_atom14(pdb_path: Path, expected_sequence: str, mdgen_repo: Path) -> np.ndarray:
    import sys
    sys.path.insert(0, str(mdgen_repo))
    import mdtraj  # type: ignore
    from mdgen import residue_constants as rc  # type: ignore

    traj = mdtraj.load_pdb(str(pdb_path))
    if traj.n_frames != 1 or traj.n_residues != len(expected_sequence):
        raise ValueError(f"{pdb_path}: unexpected frame or residue count")
    observed = "".join(rc.restype_3to1.get(res.name, "X") for res in traj.top.residues)
    if observed != expected_sequence:
        raise ValueError(f"{pdb_path}: MDGen topology sequence mismatch")
    array = np.zeros((1, traj.n_residues, 14, 3), dtype=np.float16)
    for residue_index, residue in enumerate(traj.top.residues):
        names = rc.restype_name_to_atom14_names[residue.name]
        for atom in residue.atoms:
            if atom.name in names:
                array[:, residue_index, names.index(atom.name)] = traj.xyz[:, atom.index] * 10.0
    return array


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--frozen-root", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--mdgen-repo", type=Path, required=True)
    args = parser.parse_args()

    manifest = json.loads(args.manifest.read_text(encoding="utf-8"))
    items = manifest["items"]
    args.out.mkdir(parents=True, exist_ok=True)
    for name in ("confrover/jobs", "confrover/init", "mdgen/data", "biokinema/init", "bioemu"):
        (args.out / name).mkdir(parents=True, exist_ok=True)

    split_rows = []
    bioemu_rows = []
    provenance = []
    for item in items:
        candidate_id = item["candidate_id"]
        sequence = item["model_sequence"]
        source = args.frozen_root / item["pdb_file"]
        if sha256(source) != item["pdb_sha256"]:
            raise SystemExit(f"{candidate_id}: source PDB hash mismatch")

        conf_pdb = args.out / "confrover" / "init" / f"{candidate_id}.pdb"
        confrover_pdb(source, conf_pdb, sequence)
        write_json(args.out / "confrover" / "jobs" / f"{candidate_id}.json", {
            "name": candidate_id,
            "task_mode": "forward",
            "n_replicates": 1,
            "n_frames": 100,
            "cases": [{
                "case_id": candidate_id,
                "seqres": sequence,
                "stride_in_10ps": 100,
                "conditions": str(conf_pdb.resolve()),
            }],
        })

        md_array = mdgen_atom14(source, sequence, args.mdgen_repo)
        md_path = args.out / "mdgen" / "data" / f"{candidate_id}_i40.npy"
        np.save(md_path, md_array)
        split_rows.append((candidate_id, sequence))

        bk_dir = args.out / "biokinema" / "init" / candidate_id
        bk_dir.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(source, bk_dir / "start_00.pdb")
        bioemu_rows.append((candidate_id, sequence))
        provenance.append({
            "candidate_id": candidate_id,
            "source_pdb_sha256": item["pdb_sha256"],
            "model_sequence_sha256": hashlib.sha256(sequence.encode()).hexdigest(),
            "confrover_input_sha256": sha256(conf_pdb),
            "confrover_job_sha256": sha256(args.out / "confrover" / "jobs" / f"{candidate_id}.json"),
            "mdgen_input_sha256": sha256(md_path),
            "biokinema_input_sha256": sha256(bk_dir / "start_00.pdb"),
        })

    for path, rows in (
        (args.out / "mdgen" / "split.csv", split_rows),
        (args.out / "bioemu" / "sequences.csv", bioemu_rows),
    ):
        with path.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, lineterminator="\n")
            writer.writerow(("name", "seqres"))
            writer.writerows(rows)

    write_json(args.out / "input_derivation_manifest.json", {
        "schema_version": "lockbox36-model-input-derivation-v1",
        "source_input_manifest_sha256": sha256(args.manifest),
        "candidate_count": len(items),
        "scientific_metrics_computed": False,
        "items": provenance,
    })
    print(f"MODEL INPUTS PREPARED: {len(items)} candidates")


if __name__ == "__main__":
    main()
