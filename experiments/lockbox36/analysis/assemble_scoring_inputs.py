#!/usr/bin/env python3
"""Assemble disjoint reference partitions and transferred model arrays fail-closed."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
from pathlib import Path


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def load_marker(path: Path, schema: str) -> dict:
    data = json.loads(path.read_text(encoding="utf-8"))
    if data.get("schema_version") != schema or data.get("status") != "PASS":
        raise ValueError(f"invalid marker {path}")
    return data


def link_verified(source: Path, destination: Path, expected_sha: str) -> dict:
    if not source.is_file() or sha256(source) != expected_sha:
        raise ValueError(f"source hash mismatch: {source}")
    destination.parent.mkdir(parents=True, exist_ok=True)
    if destination.exists() or destination.is_symlink():
        destination.unlink()
    try:
        os.link(source, destination)
        mode = "hardlink"
    except OSError:
        shutil.copy2(source, destination)
        mode = "copy"
    actual = sha256(destination)
    if actual != expected_sha:
        raise ValueError(f"assembled hash mismatch: {destination}")
    return {"path": str(destination), "sha256": actual, "bytes": destination.stat().st_size,
            "assembly_mode": mode}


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
            raise ValueError("--deep-markers are required for phase=all")
        partitions.append(("deep", args.deep_markers, deep_ids))
    elif args.deep_markers:
        raise ValueError("phase=broad must not receive Deep markers")

    for label, paths, expected_ids in partitions:
        seen = set()
        for marker_path in paths:
            marker = load_marker(marker_path, "lockbox36-reference-ca-partition-v1")
            ids = set(marker["candidate_ids"])
            overlap = seen & ids
            if overlap:
                raise ValueError(f"{label} partitions overlap: {sorted(overlap)}")
            seen |= ids
            for row in marker["files"]:
                cid = row["candidate_id"]
                source = marker_path.parent / f"{cid}.npz"
                record = link_verified(source, args.out / "references" / label / f"{cid}.npz",
                                       row["sha256"])
                assembled[label].append({"candidate_id": cid, **record})
        if seen != expected_ids:
            raise ValueError(
                f"{label} partition is not an exact union: missing={sorted(expected_ids-seen)}, "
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
            source = args.model_root / row["model"] / f"{row['candidate_id']}.npy"
            linked = link_verified(
                source,
                args.out / "models" / row["model"] / f"{row['candidate_id']}.npy",
                row["sha256"],
            )
            record.update(linked)
        assembled["models"].append(record)

    expected_deep = 8 if args.phase == "all" else 0
    if len(assembled["broad"]) != 36 or len(assembled["deep"]) != expected_deep:
        raise ValueError("assembled reference coverage mismatch")
    verified = sum(row["status"] == "verified" for row in assembled["models"])
    failures = [row for row in assembled["models"] if row["status"] != "verified"]
    if len(assembled["models"]) != 144 or verified != 140 or len(failures) != 4:
        raise ValueError("assembled model coverage mismatch")

    for key in assembled:
        assembled[key].sort(key=lambda row: (row.get("model", ""), row["candidate_id"]))
    marker = {
        "schema_version": "lockbox36-scoring-inputs-v1",
        "status": "PASS",
        "assembly_phase": args.phase,
        "input_manifest_sha256": sha256(args.input_manifest),
        "broad_references": 36,
        "deep_references": expected_deep,
        "model_cells_verified": verified,
        "model_cells_technical_failure": len(failures),
        "scientific_metrics_computed": False,
        **assembled,
    }
    output = args.out / "scoring_inputs.complete.json"
    output.write_text(json.dumps(marker, indent=2) + "\n", encoding="utf-8", newline="\n")
    print(f"SCORING_INPUTS_COMPLETE {output}")


if __name__ == "__main__":
    main()
