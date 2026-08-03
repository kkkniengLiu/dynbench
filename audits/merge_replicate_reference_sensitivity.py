"""Merge temporal sensitivity verdicts into an unchanged frozen report shell."""

from __future__ import annotations

import argparse
import copy
import hashlib
import json
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from dynbench.leaderboard import scorecard
from dynbench.metrics import TEMPORAL_METRICS
from dynbench.protocol import aggregate


def _close(first, second, rtol=1e-7, atol=1e-9):
    if isinstance(first, float) and isinstance(second, float):
        if math.isnan(first) and math.isnan(second):
            return True
        return math.isclose(first, second, rel_tol=rtol, abs_tol=atol)
    return first == second


def _sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--primary", required=True)
    parser.add_argument("--raw-sensitivity", required=True)
    parser.add_argument("--out", required=True)
    args = parser.parse_args()

    with open(args.primary, encoding="utf-8") as handle:
        primary = json.load(handle)
    with open(args.raw_sensitivity, encoding="utf-8") as handle:
        raw = json.load(handle)
    primary_rows = {row["name"]: row for row in primary["per_protein"]}
    raw_rows = {row["name"]: row for row in raw["per_protein"]}
    if primary_rows.keys() != raw_rows.keys() or not primary_rows:
        raise SystemExit("primary and raw sensitivity coverage differ")

    merged_rows = []
    routed = 0
    for name in sorted(primary_rows):
        merged = copy.deepcopy(primary_rows[name])
        raw_row = raw_rows[name]
        if merged.get("time_alignment") != raw_row.get("time_alignment"):
            raise SystemExit(f"{name}: time alignment changed")
        for metric in TEMPORAL_METRICS:
            if metric not in merged["metrics"]:
                continue
            if metric not in raw_row["metrics"]:
                raise SystemExit(f"{name}/{metric}: missing in raw sensitivity")
            old = merged["metrics"][metric]
            new = raw_row["metrics"][metric]
            for field in ("trivial", "model", "oracle_self"):
                if not _close(old[field], new[field]):
                    raise SystemExit(
                        f"{name}/{metric}/{field}: raw temporal quantity changed "
                        f"({old[field]!r} versus {new[field]!r})"
                    )
            if new["oracle_kind"] != "oracle_selfconsistency":
                raise SystemExit(f"{name}/{metric}: replicate reference not routed")
            merged["metrics"][metric] = copy.deepcopy(new)
            routed += 1
        merged["operational_reference_protocol"] = copy.deepcopy(
            raw_row["operational_reference_protocol"]
        )
        merged_rows.append(merged)

    output = {
        "summary": aggregate(merged_rows),
        "scorecard": scorecard(merged_rows),
        "time_contract": copy.deepcopy(primary.get("time_contract")),
        "temporal_protocol": copy.deepcopy(raw.get("temporal_protocol")),
        "validity_protocol": copy.deepcopy(primary.get("validity_protocol")),
        "audit_provenance": {
            "estimand": "temporal operational-reference sensitivity only",
            "non_temporal_metrics_source": "primary report, unchanged",
            "layer4_source": "primary report, unchanged",
            "temporal_metrics_source": "raw replicate-referenced rerun",
            "temporal_cells_routed": routed,
            "primary": {
                "path": args.primary,
                "sha256": _sha256(args.primary),
                "bytes": os.path.getsize(args.primary),
            },
            "raw_sensitivity": {
                "path": args.raw_sensitivity,
                "sha256": _sha256(args.raw_sensitivity),
                "bytes": os.path.getsize(args.raw_sensitivity),
            },
        },
        "per_protein": merged_rows,
    }
    output["temporal_protocol"]["non_temporal_and_l4_source"] = "frozen_primary"
    with open(args.out, "w", encoding="utf-8", newline="\n") as handle:
        json.dump(output, handle, indent=2, allow_nan=True)
        handle.write("\n")
    print(
        "MERGE_OK",
        f"proteins={len(merged_rows)}",
        f"temporal_cells={routed}",
        "non_temporal_and_L4=frozen_primary",
    )


if __name__ == "__main__":
    main()
