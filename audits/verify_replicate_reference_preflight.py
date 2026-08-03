"""Fail-closed checks for the replicate-referenced temporal sensitivity."""

import argparse
import json
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from dynbench.metrics import TEMPORAL_METRICS


def _equivalent(first, second, *, rtol=1e-7, atol=1e-9):
    if isinstance(first, dict) and isinstance(second, dict):
        return first.keys() == second.keys() and all(
            _equivalent(first[key], second[key], rtol=rtol, atol=atol)
            for key in first
        )
    if isinstance(first, list) and isinstance(second, list):
        return len(first) == len(second) and all(
            _equivalent(a, b, rtol=rtol, atol=atol) for a, b in zip(first, second)
        )
    if isinstance(first, (int, float)) and isinstance(second, (int, float)):
        if isinstance(first, float) and isinstance(second, float):
            if math.isnan(first) and math.isnan(second):
                return True
            return math.isclose(first, second, rel_tol=rtol, abs_tol=atol)
    return first == second


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--primary", required=True)
    parser.add_argument("--sensitivity", required=True)
    args = parser.parse_args()

    with open(args.primary, encoding="utf-8") as handle:
        primary = json.load(handle)
    with open(args.sensitivity, encoding="utf-8") as handle:
        sensitivity = json.load(handle)

    p_rows = {row["name"]: row for row in primary["per_protein"]}
    s_rows = {row["name"]: row for row in sensitivity["per_protein"]}
    assert p_rows.keys() == s_rows.keys() and p_rows, "protein coverage changed"
    assert sensitivity["temporal_protocol"]["operational_reference"] == (
        "replicate_standard_floor"
    )
    assert sensitivity["temporal_protocol"]["replicate_reference_floor_coupled"] is True

    routed = 0
    for name in sorted(p_rows):
        primary_row = p_rows[name]
        sensitivity_row = s_rows[name]
        assert _equivalent(primary_row["l4_validity"], sensitivity_row["l4_validity"]), (
            name,
            "Layer-4 changed",
        )
        assert primary_row.get("time_alignment") == sensitivity_row.get("time_alignment"), (
            name,
            "time alignment changed",
        )
        assert primary_row["metrics"].keys() == sensitivity_row["metrics"].keys()
        for metric, row in sensitivity_row["metrics"].items():
            if metric in TEMPORAL_METRICS:
                assert row["oracle_kind"] == "oracle_selfconsistency", (name, metric)
                primary_metric = primary_row["metrics"][metric]
                for field in ("trivial", "model", "oracle_self"):
                    assert _equivalent(primary_metric[field], row[field]), (
                        name,
                        metric,
                        field,
                        "raw temporal quantity changed",
                    )
                routed += 1
            else:
                assert _equivalent(row, primary_row["metrics"][metric]), (
                    name,
                    metric,
                    "non-temporal result changed",
                )

    print(
        "PREFLIGHT_OK",
        f"proteins={len(p_rows)}",
        f"temporal_cells_routed={routed}",
        "non_temporal_and_L4_identical=true",
    )


if __name__ == "__main__":
    main()
