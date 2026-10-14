"""Audit how many temporal metrics support each per-protein realdyn vote."""

from __future__ import annotations

import argparse
import json
from collections import Counter
from pathlib import Path

import numpy as np

from .metrics import TEMPORAL_METRICS


def _parse_reports(values: list[str]) -> list[tuple[str, Path]]:
    out = []
    for value in values:
        if "=" not in value:
            raise ValueError("--report entries must be NAME=REPORT_JSON")
        name, raw = value.split("=", 1)
        path = Path(raw)
        if not path.is_file():
            raise FileNotFoundError(path)
        out.append((name.strip(), path))
    return out


def audit_report(report: dict) -> dict:
    support_counts = []
    metric_verdicts = {metric: Counter() for metric in sorted(TEMPORAL_METRICS)}
    for row in report["per_protein"]:
        informative = 0
        for metric in TEMPORAL_METRICS:
            record = row.get("metrics", {}).get(metric)
            if record is None:
                metric_verdicts[metric]["MISSING"] += 1
                continue
            verdict = record.get("verdict", "MISSING")
            metric_verdicts[metric][verdict] += 1
            if verdict not in ("NA", "SATURATED", "MISSING"):
                informative += 1
        support_counts.append(informative)

    counts = np.asarray(support_counts, dtype=int)
    alignment = report.get("temporal_protocol", {})
    frame_intervals = report.get("time_contract", {}).get("frame_dt_ns_values", [])
    effective = []
    for row in report["per_protein"]:
        value = row.get("time_alignment", {}).get("effective_frame_dt_ns")
        if value is not None:
            effective.append(float(value))
    return {
        "n_proteins": int(len(counts)),
        "support_count_distribution": {
            str(key): int(value)
            for key, value in sorted(Counter(counts.tolist()).items())
        },
        "support_min": int(counts.min()) if len(counts) else None,
        "support_median": float(np.median(counts)) if len(counts) else None,
        "support_max": int(counts.max()) if len(counts) else None,
        "proteins_with_at_least_2": int(np.count_nonzero(counts >= 2)),
        "proteins_with_at_least_3": int(np.count_nonzero(counts >= 3)),
        "proteins_with_at_least_4": int(np.count_nonzero(counts >= 4)),
        "native_frame_dt_ns_values": frame_intervals,
        "effective_frame_dt_ns_values": sorted(set(effective)),
        "temporal_protocol": alignment,
        "metric_verdict_counts": {
            metric: dict(sorted(counts.items()))
            for metric, counts in metric_verdicts.items()
        },
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--report", action="append", required=True)
    parser.add_argument("--out", required=True)
    args = parser.parse_args()

    results = {}
    for name, path in _parse_reports(args.report):
        results[name] = audit_report(
            json.loads(path.read_text(encoding="utf-8"))
        )
    Path(args.out).write_text(
        json.dumps(
            {
                "schema_version": "dynbench-temporal-support-audit-v1",
                "models": results,
                "interpretation": (
                    "Support is the number of non-NA, non-SATURATED temporal "
                    "metrics available to vote for one protein. It describes "
                    "task resolution, not model performance."
                ),
            },
            indent=2,
            sort_keys=True,
        ),
        encoding="utf-8",
    )
    print(f"wrote {args.out} ({len(results)} report(s))")


if __name__ == "__main__":
    main()
