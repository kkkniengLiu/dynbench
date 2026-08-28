#!/usr/bin/env python3
"""Audit PBC-v2 reference geometry without computing temporal endpoints."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np


REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from dynbench.validity import evaluate_validity


CLASH_CEILING = 0.0007579705338954948


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--references", type=Path, required=True)
    parser.add_argument("--expected-count", type=int, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    rows = []
    for path in sorted(args.references.glob("*.npz")):
        with np.load(path) as payload:
            refs = [
                np.asarray(payload[f"rep{i}"], dtype=np.float32)
                for i in (1, 2, 3)
            ]
        report = evaluate_validity(
            refs[1],
            refs,
            ordered=True,
            clash_statistic="pair_rate",
            clash_abs_ceiling=CLASH_CEILING,
        )
        metrics = report["metrics"]
        rows.append({
            "candidate_id": path.stem,
            "status": report["status"],
            "match_verdict": report["match_verdict"],
            "rmsf_spread": metrics["rmsf_spread"],
            "clash_pair_rate": metrics["clash_pair_rate"],
            "ca_bad_bond": metrics["ca_bad_bond"],
            "drift_ratio": metrics["drift_ratio"],
        })

    failures = [
        row["candidate_id"]
        for row in rows
        if row["status"] != "VALID"
        or row["ca_bad_bond"]["guardrail"] != "PASS"
    ]
    passed = len(rows) == args.expected_count and not failures
    result = {
        "schema_version": "lockbox36-pbc-v2-reference-geometry-qa",
        "status": "PASS" if passed else "FAIL",
        "scientific_temporal_endpoints_computed": False,
        "references_verified": len(rows),
        "expected_references": args.expected_count,
        "failure_ids": failures,
        "rows": rows,
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(
        json.dumps(result, indent=2) + "\n", encoding="utf-8", newline="\n"
    )
    if not passed:
        raise SystemExit(
            f"reference QA failed: n={len(rows)} expected={args.expected_count} "
            f"failures={failures}; details={args.out}"
        )
    print(f"PBC_V2_REFERENCE_GEOMETRY_QA_PASS {args.out}")


if __name__ == "__main__":
    main()
