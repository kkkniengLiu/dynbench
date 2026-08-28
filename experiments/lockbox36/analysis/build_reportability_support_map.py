#!/usr/bin/env python3
"""Assemble the measured reportability-support points without interpolation."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[3]
DEFAULT_ATLAS = ROOT / "submission_NMI/source_data/ed5_temporal_resolution_source_data.csv"
DEFAULT_LOCKBOX = ROOT / "submission_NMI/source_data/ed6_lockbox36_d_source_data.csv"
DEFAULT_CSV = ROOT / "submission_NMI/source_data/reportability_support_map.csv"
DEFAULT_JSON = ROOT / "experiments/lockbox36/audits/pbc_v2/reportability_support_map.json"


def parse_bool(value: str) -> bool:
    return value.strip().lower() == "true"


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--atlas", type=Path, default=DEFAULT_ATLAS)
    parser.add_argument("--lockbox", type=Path, default=DEFAULT_LOCKBOX)
    parser.add_argument("--out-csv", type=Path, default=DEFAULT_CSV)
    parser.add_argument("--out-json", type=Path, default=DEFAULT_JSON)
    args = parser.parse_args()

    rows: list[dict] = []
    with args.atlas.open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            rows.append(
                {
                    "dataset": "ATLAS-82",
                    "contract": "reference-support audit",
                    "audit_arm": row["arm"],
                    "sampling_interval_ns": float(row["interval_ns"]),
                    "observation_horizon_ns": float(row["horizon_ns"]),
                    "reference_frames": int(row["frames"]),
                    "n_proteins": int(row["n_proteins"]),
                    "median_informative_temporal_metrics": float(
                        row["informative_metrics_median"]
                    ),
                    "p10_informative_temporal_metrics": float(
                        row["informative_metrics_p10"]
                    ),
                    "reference_floor_gap": float(row["oracle_minus_floor"]),
                    "gap_ci95_lo": float(row["gap_ci95_lo"]),
                    "gap_ci95_hi": float(row["gap_ci95_hi"]),
                    "resolved_grid_cells": "",
                    "grid_cells": "",
                    "resolved": parse_bool(
                        row["resolved_at_gap_0.30_support_3"]
                    ),
                    "technical_coverage": int(row["n_proteins"]),
                    "technical_na": 0,
                    "source": args.atlas.name,
                }
            )

    with args.lockbox.open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            horizon_ns = 200.0 if row["reference_horizon"].startswith("Broad") else 1000.0
            rows.append(
                {
                    "dataset": "Lockbox-36",
                    "contract": "BioKinema 10-ns contract audit",
                    "audit_arm": row["reference_horizon"].split(",", 1)[0].lower(),
                    "sampling_interval_ns": 10.0,
                    "observation_horizon_ns": horizon_ns,
                    "reference_frames": int(row["reference_frames_at_10ns"]),
                    "n_proteins": 36 if horizon_ns == 200.0 else 8,
                    "median_informative_temporal_metrics": float(
                        row["median_informative_temporal_metrics"]
                    ),
                    "p10_informative_temporal_metrics": float(
                        row["p10_informative_temporal_metrics"]
                    ),
                    "reference_floor_gap": "",
                    "gap_ci95_lo": "",
                    "gap_ci95_hi": "",
                    "resolved_grid_cells": int(row["resolved_grid_cells"]),
                    "grid_cells": int(row["grid_cells"]),
                    "resolved": parse_bool(row["primary_resolved"]),
                    "technical_coverage": int(row["technical_coverage"]),
                    "technical_na": int(row["technical_na"]),
                    "source": args.lockbox.name,
                }
            )

    fields = list(rows[0])
    args.out_csv.parent.mkdir(parents=True, exist_ok=True)
    with args.out_csv.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)

    payload = {
        "schema_version": "dynbench-reportability-support-map-v1",
        "status": "post_hoc_discrete_summary",
        "interpolation": "none",
        "claim_boundary": (
            "The rows are measured audit points from two distinct designs. They do "
            "not define a continuous phase boundary and should not be pooled as "
            "independent replications of one sampling law."
        ),
        "rows": rows,
    }
    args.out_json.parent.mkdir(parents=True, exist_ok=True)
    args.out_json.write_text(
        json.dumps(payload, indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8",
        newline="\n",
    )
    print(f"REPORTABILITY_SUPPORT_MAP_OK rows={len(rows)}")


if __name__ == "__main__":
    main()
