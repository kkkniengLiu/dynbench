"""Post-process the native-contract audit into a 5 x 3 reportability grid."""

from __future__ import annotations

import argparse
import json
from pathlib import Path


GAP_THRESHOLDS = (0.20, 0.25, 0.30, 0.35, 0.40)
SUPPORT_THRESHOLDS = (2, 3, 4)


def classify(row: dict, gap_threshold: float, support_threshold: int) -> str:
    ci_excludes_zero = row["gap_ci95_low"] > 0 or row["gap_ci95_high"] < 0
    enough_range = row["oracle_minus_floor"] >= gap_threshold and ci_excludes_zero
    enough_support = row["median_informative_metrics"] >= support_threshold
    if not enough_support:
        return "support-limited"
    if not enough_range:
        return "range-limited"
    return "resolved"


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--input",
        type=Path,
        default=Path("submission_NMI/audits/native_contract_interpretability_v8.json"),
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("submission_NMI/audits/contract_reportability_grid_v8.json"),
    )
    args = parser.parse_args()
    with args.input.open(encoding="utf-8") as handle:
        source = json.load(handle)

    primary_rows = [row for row in source["rows"] if row["readout"] == "all"]
    cells = []
    for gap in GAP_THRESHOLDS:
        for support in SUPPORT_THRESHOLDS:
            verdicts = {
                row["model"]: classify(row, gap, support) for row in primary_rows
            }
            cells.append(
                {
                    "minimum_oracle_floor_gap": gap,
                    "minimum_median_informative_metrics": support,
                    "confidence_interval_must_exclude_zero": True,
                    "verdicts": verdicts,
                    "resolved_models": sorted(
                        model for model, verdict in verdicts.items() if verdict == "resolved"
                    ),
                }
            )

    stability = {}
    for row in primary_rows:
        statuses = [cell["verdicts"][row["model"]] for cell in cells]
        stability[row["model"]] = {
            "status_set": sorted(set(statuses)),
            "resolved_cells": sum(status == "resolved" for status in statuses),
            "cells_total": len(cells),
        }

    output = {
        "schema_version": "dynbench-contract-reportability-grid-v1",
        "source": str(args.input),
        "grid": {
            "minimum_oracle_floor_gap": list(GAP_THRESHOLDS),
            "minimum_median_informative_metrics": list(SUPPORT_THRESHOLDS),
            "cells": len(cells),
        },
        "cells": cells,
        "model_stability": stability,
        "claim_boundary": [
            "This is a post hoc operational robustness grid, not a preregistered rule search.",
            "It changes reportability labels only and never recomputes model trajectories or metric verdicts.",
            "A label change between range-limited and support-limited does not make a contract reportable.",
        ],
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", encoding="utf-8", newline="\n") as handle:
        json.dump(output, handle, indent=2, allow_nan=False)
        handle.write("\n")


if __name__ == "__main__":
    main()
