#!/usr/bin/env python3
"""Select the first lexicographic Lockbox candidate with a non-trivial MSA."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from protenix.data.msa_featurizer import msa_search


def unique_a3m_depth(path: Path) -> tuple[str, int]:
    lines = [line.strip() for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]
    sequences = [line.replace("-", "").upper() for line in lines if not line.startswith(">")]
    if not sequences:
        raise RuntimeError(f"empty A3M: {path}")
    return sequences[0], len(set(sequences))


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--cache-root", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    manifest = json.loads(args.manifest.read_text(encoding="utf-8"))
    attempts = []
    selected = None
    for item in sorted(manifest["items"], key=lambda value: value["candidate_id"]):
        candidate = item["candidate_id"]
        sequence = item["model_sequence"].upper()
        result_dirs = msa_search([sequence], str(args.cache_root / candidate), "protenix")
        a3m = Path(result_dirs[0]) / "non_pairing.a3m"
        query, depth = unique_a3m_depth(a3m)
        query_matched = query == sequence
        attempts.append({
            "candidate_id": candidate,
            "query_matched": query_matched,
            "unique_a3m_depth": depth,
        })
        if query_matched and depth >= 2:
            selected = candidate
            break

    payload = {
        "schema_version": "lockbox36-biokinema-preflight-selection-v1",
        "selection_rule": "first lexicographic candidate with query-matched unique A3M depth >= 2",
        "scientific_metrics_computed": False,
        "selected_candidate": selected,
        "attempts": attempts,
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8", newline="\n")
    if selected is None:
        raise SystemExit("no Lockbox candidate satisfies the intended-MSA technical preflight gate")
    print(f"BIOKINEMA PREFLIGHT CANDIDATE: {selected}")


if __name__ == "__main__":
    main()
