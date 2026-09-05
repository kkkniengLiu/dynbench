#!/usr/bin/env python
"""Protein-level paired bootstrap for the frozen rate-distortion control."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import numpy as np


RATES = (0.25, 0.5, 1.0, 2.0, 4.0)
MEASURES = (
    "L2_pass_fraction",
    "L3_temporal_pass_fraction",
    "L4_valid",
    "postgate_kinetic_pass",
)


def interval(values: np.ndarray) -> list[float]:
    return [float(np.quantile(values, 0.025)), float(np.quantile(values, 0.975))]


def load_rows(path: Path) -> list[dict]:
    with path.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    numeric = {
        "rate_multiplier", "seed", "stationary_residual",
        "transition_distortion_l1", "empirical_occupancy_tv", *MEASURES,
    }
    for row in rows:
        for key in numeric:
            row[key] = float(row[key])
    return rows


def protein_matrix(rows: list[dict], measure: str) -> tuple[list[str], np.ndarray]:
    proteins = sorted({row["protein"] for row in rows})
    matrix = np.full((len(proteins), len(RATES)), np.nan, dtype=float)
    for i, protein in enumerate(proteins):
        for j, rate in enumerate(RATES):
            values = [
                row[measure] for row in rows
                if row["protein"] == protein and row["rate_multiplier"] == rate
            ]
            if len(values) != 5:
                raise ValueError(f"{protein} rate {rate} {measure}: expected five seeds")
            matrix[i, j] = float(np.mean(values))
    if not np.isfinite(matrix).all():
        raise ValueError(f"non-finite protein-level values for {measure}")
    return proteins, matrix


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--draws", type=int, default=2000)
    parser.add_argument("--seed", type=int, default=0)
    args = parser.parse_args()

    manifest = json.loads(args.manifest.read_text(encoding="utf-8"))
    if manifest.get("status") != "complete":
        raise SystemExit("refusing to analyse a non-complete audit")
    if manifest.get("cells_verified") != manifest.get("cells_expected"):
        raise SystemExit("manifest cell counts do not match")
    if manifest.get("n_proteins") != 82:
        raise SystemExit("full analysis requires all 82 proteins")

    rows = load_rows(args.source)
    if len(rows) != 82 * 5 * 5:
        raise SystemExit(f"expected 2050 source rows, found {len(rows)}")
    residual_max = max(row["stationary_residual"] for row in rows)
    if residual_max > 1e-10:
        raise SystemExit("stationary-distribution integrity gate failed")

    rng = np.random.default_rng(args.seed)
    indices = rng.integers(0, 82, size=(args.draws, 82))
    results = {}
    for measure in MEASURES:
        proteins, matrix = protein_matrix(rows, measure)
        means = matrix.mean(axis=0)
        boot = matrix[indices].mean(axis=1)
        rate_results = {}
        for j, rate in enumerate(RATES):
            rate_results[str(rate)] = {
                "mean": float(means[j]),
                "ci95": interval(boot[:, j]),
            }
        baseline_index = RATES.index(1.0)
        contrasts = {}
        for rate in (0.25, 0.5, 2.0, 4.0):
            j = RATES.index(rate)
            paired = matrix[:, j] - matrix[:, baseline_index]
            paired_boot = paired[indices].mean(axis=1)
            contrasts[f"{rate}_minus_1.0"] = {
                "mean": float(paired.mean()),
                "ci95": interval(paired_boot),
            }
        results[measure] = {
            "n_proteins": len(proteins),
            "rates": rate_results,
            "paired_contrasts": contrasts,
        }

    severe_rates = ("0.25_minus_1.0", "4.0_minus_1.0")
    integrity = {}
    for contrast in severe_rates:
        integrity[contrast] = {
            "L2_abs_change_le_0.05": abs(
                results["L2_pass_fraction"]["paired_contrasts"][contrast]["mean"]
            ) <= 0.05,
            "L4_abs_change_le_0.05": abs(
                results["L4_valid"]["paired_contrasts"][contrast]["mean"]
            ) <= 0.05,
            "L3_decreases": (
                results["L3_temporal_pass_fraction"]["paired_contrasts"][contrast]["mean"] < 0
            ),
        }

    output = {
        "schema_version": "rate-distortion-analysis-v2",
        "bootstrap": {"draws": args.draws, "seed": args.seed, "unit": "protein"},
        "n_source_rows": len(rows),
        "n_proteins": 82,
        "n_seeds_per_cell": 5,
        "stationary_residual_max": residual_max,
        "results": results,
        "pre_specified_integrity_readout": integrity,
        "claim_boundary": (
            "Audit-only stationary-matched reversible-MSM control. It tests sensitivity to "
            "systematic transition-rate error and does not replace a model leaderboard row."
        ),
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(output, indent=2), encoding="utf-8")
    print(json.dumps(output, indent=2))


if __name__ == "__main__":
    main()
