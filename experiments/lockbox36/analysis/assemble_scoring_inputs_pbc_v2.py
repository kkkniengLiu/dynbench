#!/usr/bin/env python3
"""Assemble PBC-corrected Lockbox references with the unchanged model panel."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from experiments.lockbox36.analysis.assemble_scoring_inputs import link_verified, sha256


REFERENCE_SCHEMA = "lockbox36-reference-ca-partition-v2-pbc-whole"


def load_marker(path: Path, schema: str) -> dict:
    data = json.loads(path.read_text(encoding="utf-8"))
    if data.get("schema_version") != schema or data.get("status") != "PASS":
        raise ValueError(f"invalid marker {path}")
    return data


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input-manifest", type=Path, required=True)
    parser.add_argument("--broad-markers", type=Path, nargs="+", required=True)
    parser.add_argument("--deep-markers", type=Path, nargs="*", default=[])
    parser.add_argument("--model-marker", type=Path, required=True)
    parser.add_argument("--model-root", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--phase", choices=("broad", "all"), default="all")
    args = parser.parse_args()

    inputs = json.loads(args.input_manifest.read_text(encoding="utf-8"))
    all_ids = {row["candidate_id"] for row in inputs["items"]}
    deep_ids = {row["candidate_id"] for row in inputs["items"] if row["deep_subset"]}
    assembled = {"broad": [], "deep": [], "models": []}

    partitions = [("broad", args.broad_markers, all_ids)]
    if args.phase == "all":
        if not args.deep_markers:
            raise ValueError("--deep-markers required for phase=all")
        partitions.append(("deep", args.deep_markers, deep_ids))
    elif args.deep_markers:
        raise ValueError("phase=broad must not receive Deep markers")

    for label, paths, expected_ids in partitions:
        seen = set()
        for marker_path in paths:
            marker = load_marker(marker_path, REFERENCE_SCHEMA)
            ids = set(marker["candidate_ids"])
            if seen & ids:
                raise ValueError(f"{label} partitions overlap: {sorted(seen & ids)}")
            seen |= ids
            for row in marker["files"]:
                if any(source.get("bad_ca_bond_count") != 0 for source in row["sources"].values()):
                    raise ValueError(f"PBC marker contains residual chain break: {row['candidate_id']}")
                cid = row["candidate_id"]
                linked = link_verified(
                    marker_path.parent / f"{cid}.npz",
                    args.out / "references" / label / f"{cid}.npz",
                    row["sha256"],
                )
                assembled[label].append({"candidate_id": cid, **linked})
        if seen != expected_ids:
            raise ValueError(
                f"{label} partition is not exact: missing={sorted(expected_ids-seen)}, "
                f"extra={sorted(seen-expected_ids)}"
            )

    model_marker = load_marker(args.model_marker, "lockbox36-model-ca-v1")
    model_pairs = [(row["model"], row["candidate_id"]) for row in model_marker["records"]]
    expected_pairs = {
        (model, candidate)
        for model in ("confrover", "mdgen", "biokinema", "bioemu")
        for candidate in all_ids
    }
    if len(model_pairs) != len(set(model_pairs)) or set(model_pairs) != expected_pairs:
        raise ValueError("model marker is not the exact duplicate-free 4 x 36 panel")
    for row in model_marker["records"]:
        record = {"model": row["model"], "candidate_id": row["candidate_id"],
                  "status": row["status"]}
        if row["status"] == "verified":
            record.update(link_verified(
                args.model_root / row["model"] / f"{row['candidate_id']}.npy",
                args.out / "models" / row["model"] / f"{row['candidate_id']}.npy",
                row["sha256"],
            ))
        assembled["models"].append(record)

    expected_deep = 8 if args.phase == "all" else 0
    verified = sum(row["status"] == "verified" for row in assembled["models"])
    failures = [row for row in assembled["models"] if row["status"] != "verified"]
    if len(assembled["broad"]) != 36 or len(assembled["deep"]) != expected_deep:
        raise ValueError("assembled reference coverage mismatch")
    if len(assembled["models"]) != 144 or verified != 140 or len(failures) != 4:
        raise ValueError("assembled model coverage mismatch")

    for key in assembled:
        assembled[key].sort(key=lambda row: (row.get("model", ""), row["candidate_id"]))
    output = args.out / "scoring_inputs.complete.json"
    marker = {
        "schema_version": "lockbox36-scoring-inputs-pbc-v2",
        "status": "PASS",
        "assembly_phase": args.phase,
        "reference_preprocessing": "triclinic_minimum_image_ca_chain",
        "input_manifest_sha256": sha256(args.input_manifest),
        "broad_references": 36,
        "deep_references": expected_deep,
        "model_cells_verified": verified,
        "model_cells_technical_failure": len(failures),
        "scientific_metrics_computed": False,
        **assembled,
    }
    output.write_text(json.dumps(marker, indent=2) + "\n", encoding="utf-8", newline="\n")
    print(f"SCORING_INPUTS_PBC_V2_COMPLETE {output}")


if __name__ == "__main__":
    main()
