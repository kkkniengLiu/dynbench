"""Validate Layer 4 against a held-out C-alpha virtual-angle diagnostic.

The virtual C-alpha bond-angle distribution is not one of the production
Layer-4 guardrails. This audit asks whether trajectories rejected by Layer 4
also show larger reference-normalised deviations on that withheld readout.
It remains a C-alpha geometric audit and is not an energetic validation.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np


VALID = "VALID"


def wasserstein_1d(first: np.ndarray, second: np.ndarray) -> float:
    """Exact first Wasserstein distance between two one-dimensional samples."""
    first = np.sort(np.asarray(first, dtype=float))
    second = np.sort(np.asarray(second, dtype=float))
    values = np.sort(np.concatenate([first, second]))
    if len(values) < 2:
        return 0.0
    deltas = np.diff(values)
    first_cdf = np.searchsorted(first, values[:-1], side="right") / len(first)
    second_cdf = np.searchsorted(second, values[:-1], side="right") / len(second)
    return float(np.sum(np.abs(first_cdf - second_cdf) * deltas))


def average_ranks(values: np.ndarray) -> np.ndarray:
    order = np.argsort(values, kind="mergesort")
    ranks = np.empty(len(values), dtype=float)
    start = 0
    while start < len(values):
        stop = start + 1
        while stop < len(values) and values[order[stop]] == values[order[start]]:
            stop += 1
        ranks[order[start:stop]] = 0.5 * (start + stop - 1) + 1.0
        start = stop
    return ranks


def spearman_rho(first: np.ndarray, second: np.ndarray) -> float:
    x = average_ranks(np.asarray(first, dtype=float))
    y = average_ranks(np.asarray(second, dtype=float))
    if np.std(x) == 0 or np.std(y) == 0:
        return math.nan
    return float(np.corrcoef(x, y)[0, 1])


def angles(ca: np.ndarray) -> np.ndarray:
    if ca.ndim != 3 or ca.shape[1] < 3 or ca.shape[2] != 3:
        return np.asarray([], dtype=float)
    left = ca[:, :-2] - ca[:, 1:-1]
    right = ca[:, 2:] - ca[:, 1:-1]
    denom = np.linalg.norm(left, axis=-1) * np.linalg.norm(right, axis=-1)
    mask = denom > 1e-12
    cosine = np.zeros_like(denom)
    cosine[mask] = np.sum(left * right, axis=-1)[mask] / denom[mask]
    values = np.arccos(np.clip(cosine[mask], -1.0, 1.0))
    return values[np.isfinite(values)]


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def bootstrap_group_difference(
    valid: np.ndarray, invalid: np.ndarray, draws: int, seed: int
) -> dict | None:
    if len(valid) < 2 or len(invalid) < 2:
        return None
    rng = np.random.default_rng(seed)
    samples = np.empty(draws, dtype=float)
    for i in range(draws):
        v = valid[rng.integers(0, len(valid), len(valid))]
        x = invalid[rng.integers(0, len(invalid), len(invalid))]
        samples[i] = float(np.mean(x) - np.mean(v))
    return {
        "invalid_minus_valid_mean": float(np.mean(invalid) - np.mean(valid)),
        "ci95_low": float(np.percentile(samples, 2.5)),
        "ci95_high": float(np.percentile(samples, 97.5)),
        "bootstrap_draws": draws,
    }


def audit_entry(model: str, report_path: Path, submission_dir: Path, draws: int, seed: int) -> dict:
    with report_path.open(encoding="utf-8") as handle:
        report = json.load(handle)
    report_rows = {row["name"]: row for row in report["per_protein"]}
    rows = []
    missing = []
    for name, report_row in sorted(report_rows.items()):
        path = submission_dir / f"{name}.npz"
        if not path.exists():
            missing.append(name)
            continue
        with np.load(path, allow_pickle=False) as data:
            model_angles = angles(np.asarray(data["model_ca"], dtype=float))
            rep_keys = sorted(
                (key for key in data.files if key.startswith("rep_")),
                key=lambda key: int(key.split("_")[1]),
            )
            if len(rep_keys) < 2:
                raise ValueError(f"{path} has fewer than two reference replicates")
            fit_angles = [angles(np.asarray(data[key], dtype=float)) for key in rep_keys[:-1]]
            eval_angles = angles(np.asarray(data[rep_keys[-1]], dtype=float))
        if not len(model_angles) or not len(eval_angles) or any(not len(v) for v in fit_angles):
            missing.append(name)
            continue

        ref_noise = max(wasserstein_1d(v, eval_angles) for v in fit_angles)
        model_distance = wasserstein_1d(model_angles, eval_angles)
        ratio = model_distance / max(ref_noise, 1e-12)
        pooled_fit = np.concatenate(fit_angles)
        lo, hi = np.quantile(pooled_fit, [0.005, 0.995])
        model_outlier = float(np.mean((model_angles < lo) | (model_angles > hi)))
        eval_outlier = float(np.mean((eval_angles < lo) | (eval_angles > hi)))
        l4_status = report_row["l4_validity"]["status"]
        rows.append(
            {
                "name": name,
                "l4_status": l4_status,
                "l4_valid": l4_status == VALID,
                "angle_w1_radians": float(model_distance),
                "replicate_noise_w1_radians": float(ref_noise),
                "reference_normalised_angle_w1": float(ratio),
                "log1p_reference_normalised_angle_w1": float(np.log1p(ratio)),
                "model_angle_outlier_fraction": model_outlier,
                "eval_angle_outlier_fraction": eval_outlier,
                "excess_angle_outlier_fraction": model_outlier - eval_outlier,
            }
        )
    if missing:
        raise RuntimeError(f"{model}: missing or unusable submissions for {missing[:5]} ({len(missing)} total)")

    valid_rows = [row for row in rows if row["l4_valid"]]
    invalid_rows = [row for row in rows if not row["l4_valid"]]
    valid_log = np.asarray([row["log1p_reference_normalised_angle_w1"] for row in valid_rows])
    invalid_log = np.asarray([row["log1p_reference_normalised_angle_w1"] for row in invalid_rows])
    binary = np.asarray([1.0 if row["l4_valid"] else 0.0 for row in rows])
    deviations = np.asarray([row["log1p_reference_normalised_angle_w1"] for row in rows])
    if len(set(binary)) > 1:
        rho = spearman_rho(binary, deviations)
    else:
        rho = math.nan
    return {
        "model": model,
        "n_proteins": len(rows),
        "n_l4_valid": len(valid_rows),
        "n_l4_invalid": len(invalid_rows),
        "median_reference_normalised_angle_w1": {
            "l4_valid": float(np.median(np.expm1(valid_log))) if len(valid_log) else None,
            "l4_invalid": float(np.median(np.expm1(invalid_log))) if len(invalid_log) else None,
        },
        "heldout_deviation_by_l4": bootstrap_group_difference(valid_log, invalid_log, draws, seed),
        "spearman_l4_valid_vs_heldout_deviation": {
            "rho": None if not math.isfinite(rho) else float(rho),
            "p_value": None,
            "note": "Descriptive only; inferential result is the protein bootstrap group difference.",
        },
        "per_protein": rows,
        "inputs": {
            "report": {"path": str(report_path), "sha256": sha256(report_path)},
            "submission_dir": str(submission_dir),
        },
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--entry",
        nargs=3,
        action="append",
        metavar=("MODEL", "REPORT", "SUBMISSION_DIR"),
        required=True,
    )
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--bootstrap", type=int, default=2000)
    parser.add_argument("--seed", type=int, default=20260801)
    args = parser.parse_args()
    models = []
    for i, (model, report, submission) in enumerate(args.entry):
        models.append(
            audit_entry(
                model,
                Path(report),
                Path(submission),
                args.bootstrap,
                args.seed + i,
            )
        )
    result = {
        "schema_version": "dynbench-l4-heldout-ca-angle-audit-v1",
        "heldout_readout": "virtual C-alpha bond-angle distribution",
        "used_by_production_l4": False,
        "models": models,
        "claim_boundary": [
            "The audit tests concordance with a withheld C-alpha geometric readout.",
            "It does not validate force-field energy, side-chain packing, solvent compatibility or thermodynamic stability.",
            "Concordance is supporting evidence and does not optimize or replace any Layer-4 threshold.",
        ],
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", encoding="utf-8", newline="\n") as handle:
        json.dump(result, handle, indent=2, allow_nan=False)
        handle.write("\n")


if __name__ == "__main__":
    main()
