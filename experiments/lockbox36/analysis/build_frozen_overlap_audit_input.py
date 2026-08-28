#!/usr/bin/env python3
"""Build the sequence-screen input from the frozen Lockbox-36 model manifest."""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input-manifest", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    manifest = json.loads(args.input_manifest.read_text(encoding="utf-8"))
    if manifest.get("schema_version") != "lockbox36-model-inputs-v1":
        raise ValueError("unexpected frozen input manifest schema")
    candidates = []
    for item in manifest["items"]:
        sequence = item["model_sequence"]
        candidates.append({
            "polymer_entity_id": item["candidate_id"],
            "accepted": True,
            "selected_auth_chain": "frozen_model_sequence",
            "chain_attempts": [{
                "chain": "frozen_model_sequence",
                "coordinate_sequence": sequence,
            }],
        })
    if len(candidates) != manifest["selection_count"]:
        raise ValueError("frozen selection coverage mismatch")
    payload = {
        "schema_version": "lockbox36-frozen-overlap-screen-input-v1",
        "input_manifest_sha256": sha256(args.input_manifest),
        "sequence_field": "model_sequence",
        "candidate_count": len(candidates),
        "candidates": candidates,
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8", newline="\n")
    print(f"LOCKBOX36_FROZEN_OVERLAP_INPUT_PASS {len(candidates)} {args.out}")


if __name__ == "__main__":
    main()
