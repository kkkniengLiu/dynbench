#!/usr/bin/env python3
"""Build a content-addressed manifest for the frozen Lockbox model inputs."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path


AA3_TO_1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def ca_sequence(path: Path) -> str:
    residues: list[tuple[str, str, str]] = []
    seen: set[tuple[str, str, str]] = set()
    with path.open(encoding="ascii", errors="strict") as handle:
        for line in handle:
            if not line.startswith("ATOM  ") or line[12:16].strip() != "CA":
                continue
            altloc = line[16]
            if altloc not in (" ", "A"):
                continue
            key = (line[21], line[22:26].strip(), line[26])
            if key in seen:
                continue
            resname = line[17:20].strip()
            if resname not in AA3_TO_1:
                raise ValueError(f"{path}: unsupported CA residue {resname} at {key}")
            seen.add(key)
            residues.append((key[0], key[1] + key[2], AA3_TO_1[resname]))
    if not residues:
        raise ValueError(f"{path}: no CA atoms")
    return "".join(item[2] for item in residues)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--selection", type=Path, required=True)
    parser.add_argument("--chain-root", type=Path, required=True)
    parser.add_argument("--freeze", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    freeze = json.loads(args.freeze.read_text(encoding="utf-8"))
    selection_hash = sha256(args.selection)
    if selection_hash != freeze["selection_sha256"]:
        raise SystemExit("selection SHA-256 does not match the frozen marker")

    with args.selection.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))
    if len(rows) != freeze["selection_count"]:
        raise SystemExit("selection count does not match the frozen marker")

    items = []
    for row in rows:
        candidate_id = row["candidate_id"]
        path = args.chain_root / f"{candidate_id}.pdb"
        if not path.is_file():
            raise SystemExit(f"missing frozen chain PDB: {path}")
        observed = ca_sequence(path)
        expected = row["sequence"].strip().upper()
        offset = expected.find(observed)
        if offset < 0:
            raise SystemExit(
                f"{candidate_id}: PDB CA sequence is not a contiguous terminally "
                "trimmed view of the frozen canonical sequence"
            )
        trim_left = offset
        trim_right = len(expected) - offset - len(observed)
        items.append({
            "candidate_id": candidate_id,
            "canonical_sequence": expected,
            "canonical_length": len(expected),
            "model_sequence": observed,
            "model_length": len(observed),
            "terminal_trim_left": trim_left,
            "terminal_trim_right": trim_right,
            "deep_subset": row["deep_subset"] == "1",
            "pdb_file": f"chains/{candidate_id}.pdb",
            "pdb_sha256": sha256(path),
        })

    payload = {
        "schema_version": "lockbox36-model-inputs-v1",
        "experiment_id": freeze["experiment_id"],
        "selection_sha256": selection_hash,
        "selection_count": len(items),
        "deep_count": sum(item["deep_subset"] for item in items),
        "model_outputs_consulted": False,
        "items": items,
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8", newline="\n")
    print(f"INPUT MANIFEST WRITTEN: {len(items)} proteins; {payload['deep_count']} deep")


if __name__ == "__main__":
    main()
