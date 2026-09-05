#!/usr/bin/env python
"""Generate and score stationary-matched trajectories with distorted rates."""

from __future__ import annotations

import argparse
import copy
import csv
import hashlib
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from dynbench.anchors import build_anchors, split_trajectory
from dynbench.leaderboard import CLASS_LAYER
from dynbench.metrics import (
    METRIC_CLASS,
    TEMPORAL_METRICS,
    _kmeans,
    pca_basis,
    project,
    tica_basis,
)
from dynbench.protocol import (
    REPLICATE_ORACLE_METRICS,
    _err,
    compute_all_metrics,
    verdict_for_metric,
)
from dynbench.validity import evaluate_validity
from dynbench.validity import DRIFT_ABS_CEIL, drift_ratio


RATES = (0.25, 0.5, 1.0, 2.0, 4.0)
SEEDS = (11, 23, 47, 71, 101)
CLASH_CEILING = 0.0007579705338954948
L2_METRICS = {
    metric for metric, klass in METRIC_CLASS.items()
    if CLASS_LAYER.get(klass) == "L2"
}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _rep_key(key: str) -> int:
    return int(key.rsplit("_", 1)[-1])


def load_replicates(path: Path) -> list[np.ndarray]:
    with np.load(path, allow_pickle=False) as data:
        keys = sorted(
            (key for key in data.files
             if key.startswith("rep_") and not key.startswith("rep_bb")),
            key=_rep_key,
        )
        reps = [np.asarray(data[key], dtype=np.float64) for key in keys]
    if len(reps) != 3:
        raise ValueError(f"{path.name}: expected exactly three reference replicates")
    if any(rep.shape != reps[0].shape for rep in reps):
        raise ValueError(f"{path.name}: reference replicate shapes differ")
    return reps


def fit_reversible_msm(
    fit_reps: list[np.ndarray],
    n_modes: int = 4,
    n_micro: int = 20,
) -> dict:
    cat = np.concatenate(fit_reps, axis=0)
    try:
        mean, vectors = tica_basis(cat, n_modes=n_modes, lag=1)
        basis = "tica"
    except Exception:
        mean, vectors = pca_basis(cat, n_modes=n_modes)
        basis = "pca"
    projection = project(cat, mean, vectors)
    k = max(2, min(n_micro, len(cat) // 5))
    labels, _ = _kmeans(projection, k, seed=0)
    occupied = np.unique(labels)
    if len(occupied) < k:
        remap = {int(old): new for new, old in enumerate(occupied)}
        labels = np.asarray([remap[int(label)] for label in labels], dtype=int)
        k = len(occupied)
    if k < 2:
        raise ValueError("clustering produced fewer than two occupied microstates")

    counts = np.zeros((k, k), dtype=float)
    offset = 0
    labels_by_rep = []
    for rep in fit_reps:
        current = labels[offset:offset + len(rep)]
        labels_by_rep.append(current)
        np.add.at(counts, (current[:-1], current[1:]), 1.0)
        offset += len(rep)
    if offset != len(cat):
        raise AssertionError("replicate boundary accounting failed")

    reversible_counts = 0.5 * (counts + counts.T) + 1e-8
    matrix = reversible_counts / reversible_counts.sum(axis=1, keepdims=True)
    pi = reversible_counts.sum(axis=1)
    pi /= pi.sum()
    residual = float(np.max(np.abs(pi @ matrix - pi)))
    if residual > 1e-10:
        raise ValueError(f"fitted stationary residual {residual:.3e} exceeds tolerance")

    by_state = {state: np.where(labels == state)[0] for state in range(k)}
    if any(len(indices) == 0 for indices in by_state.values()):
        raise ValueError("empty emission state after clustering")
    return {
        "coordinates": cat,
        "labels": labels,
        "labels_by_rep": labels_by_rep,
        "by_state": by_state,
        "matrix": matrix,
        "pi": pi,
        "basis": basis,
        "k": k,
        "stationary_residual": residual,
    }


def scale_transition(matrix: np.ndarray, rate: float) -> np.ndarray:
    matrix = np.asarray(matrix, float)
    if rate in (0.25, 0.5):
        scaled = (1.0 - rate) * np.eye(len(matrix)) + rate * matrix
    elif rate in (1.0, 2.0, 4.0):
        scaled = np.linalg.matrix_power(matrix, int(rate))
    else:
        raise ValueError(f"unsupported frozen rate multiplier: {rate}")
    scaled = np.clip(scaled, 0.0, None)
    scaled /= scaled.sum(axis=1, keepdims=True)
    return scaled


def stationary_counts(pi: np.ndarray, n_frames: int) -> np.ndarray:
    expected = np.asarray(pi, float) * n_frames
    counts = np.floor(expected).astype(int)
    remainder = n_frames - int(counts.sum())
    if remainder:
        order = np.argsort(-(expected - counts), kind="stable")
        counts[order[:remainder]] += 1
    if counts.sum() != n_frames or np.any(counts < 0):
        raise AssertionError("stationary count allocation failed")
    return counts


def fixed_emissions(model: dict, counts: np.ndarray, seed: int) -> tuple[dict, str]:
    rng = np.random.default_rng(seed)
    emissions = {}
    canonical = []
    for state, count in enumerate(counts):
        if count == 0:
            emissions[state] = np.empty((0,) + model["coordinates"].shape[1:], dtype=float)
            continue
        source_indices = rng.choice(model["by_state"][state], size=count, replace=True)
        values = np.asarray(model["coordinates"][source_indices], float)
        emissions[state] = values
        canonical.append(values)
    canonical_array = np.concatenate(canonical, axis=0)
    digest = hashlib.sha256(np.ascontiguousarray(canonical_array).tobytes()).hexdigest()
    return emissions, digest


def conditioned_state_path(matrix: np.ndarray, counts: np.ndarray, seed: int) -> np.ndarray:
    """Order an exact state multiset using rate-specific transition weights."""
    rng = np.random.default_rng(seed)
    remaining = np.asarray(counts, int).copy()
    n_frames = int(remaining.sum())
    states = np.empty(n_frames, dtype=int)
    start_prob = remaining / remaining.sum()
    current = int(rng.choice(len(remaining), p=start_prob))
    for frame in range(n_frames):
        states[frame] = current
        remaining[current] -= 1
        if frame == n_frames - 1:
            break
        weights = matrix[current] * remaining
        if weights.sum() <= 0:
            weights = remaining.astype(float)
        weights /= weights.sum()
        current = int(rng.choice(len(remaining), p=weights))
    if np.any(remaining != 0):
        raise AssertionError("conditioned path did not consume the fixed state multiset")
    return states


def emit_path(emissions: dict, states: np.ndarray) -> np.ndarray:
    cursors = {state: 0 for state in emissions}
    output = np.empty((len(states),) + next(iter(emissions.values())).shape[1:], dtype=float)
    for frame, state_value in enumerate(states):
        state = int(state_value)
        output[frame] = emissions[state][cursors[state]]
        cursors[state] += 1
    if any(cursors[state] != len(values) for state, values in emissions.items()):
        raise AssertionError("emission multiset was not consumed exactly once")
    if not np.isfinite(output).all():
        raise ValueError("generated trajectory contains non-finite coordinates")
    return output


def coordinate_multiset_sha(model: np.ndarray) -> str:
    flat = np.ascontiguousarray(model).reshape(len(model), -1)
    order = np.lexsort(flat.T[::-1])
    return hashlib.sha256(np.ascontiguousarray(flat[order]).tobytes()).hexdigest()


def empirical_transition_matrix(states: np.ndarray, k: int) -> np.ndarray:
    counts = np.full((k, k), 1e-8, dtype=float)
    np.add.at(counts, (states[:-1], states[1:]), 1.0)
    return counts / counts.sum(axis=1, keepdims=True)


def prepare_reference(reps: list[np.ndarray]) -> dict:
    fit_list, ref_eval = split_trajectory(None, replicates=reps)
    anchors = build_anchors(fit_list, ref_eval, n_modes=10, rng=np.random.default_rng(0))
    anchor_metrics = {
        name: compute_all_metrics(prediction, ref_eval, n_modes=10)
        for name, prediction in anchors.items()
    }
    floor_each = [
        compute_all_metrics(fit, ref_eval, n_modes=10) for fit in fit_list
    ]
    return {
        "fit_list": fit_list,
        "ref_eval": ref_eval,
        "anchor_metrics": anchor_metrics,
        "floor_each": floor_each,
    }


def evaluate_cached(model: np.ndarray, context: dict, metric_scope: str) -> dict:
    model_metrics = compute_all_metrics(
        model, context["ref_eval"], n_modes=10, metric_scope=metric_scope
    )
    metrics_by_pred = {"model": model_metrics, **context["anchor_metrics"]}

    def floor(metric: str) -> float:
        values = [_err(metric, row.get(metric)) for row in context["floor_each"]]
        values = [value for value in values if np.isfinite(value)]
        if values:
            quantile = 1.0 if len(values) < 4 else 0.9
            return float(np.quantile(values, quantile))
        return _err(metric, context["anchor_metrics"]["oracle_selfconsistency"].get(metric))

    if metric_scope == "temporal":
        allowed = set(TEMPORAL_METRICS)
    elif metric_scope == "non_temporal":
        allowed = set(L2_METRICS)
    else:
        raise ValueError(f"unsupported cached scope {metric_scope}")
    metric_names = sorted(allowed)
    results = {}
    for metric in metric_names:
        if METRIC_CLASS.get(metric, "B") in ("A", "L1"):
            trivial_key, oracle_key = "trivial_static", "trivial"
        elif metric in REPLICATE_ORACLE_METRICS:
            trivial_key, oracle_key = "trivial", "oracle_selfconsistency"
        else:
            trivial_key, oracle_key = "trivial", "oracle_ou"
        trivial = _err(metric, context["anchor_metrics"][trivial_key].get(metric))
        model_error = _err(metric, model_metrics.get(metric))
        oracle = _err(metric, context["anchor_metrics"][oracle_key].get(metric))
        noise = floor(metric)
        verdict, oracle_closure, model_closure = verdict_for_metric(
            trivial, model_error, oracle, noise
        )
        results[metric] = {
            "verdict": verdict,
            "oracle_closure": oracle_closure,
            "model_closure": model_closure,
        }

    return {"metrics": results}


def static_validity(model: np.ndarray, context: dict) -> dict:
    return evaluate_validity(
        model,
        [*context["fit_list"], context["ref_eval"]],
        ordered=False,
        clash_statistic="pair_rate",
        clash_abs_ceiling=CLASH_CEILING,
    )


def validity_with_cached_static(model: np.ndarray, context: dict, static: dict) -> tuple[str, float]:
    result = copy.deepcopy(static)
    refs = [*context["fit_list"], context["ref_eval"]]
    model_drift = float(drift_ratio(model))
    ref_drifts = [float(drift_ratio(ref)) for ref in refs]
    drift_fail = model_drift > max(max(ref_drifts) * 1.5, DRIFT_ABS_CEIL)
    static_status = result["status"]
    if static_status == "INVALID_GEOMETRY":
        status = static_status
    elif static_status == "TOO_HOT_OR_DIVERGED" or drift_fail:
        status = "TOO_HOT_OR_DIVERGED"
    elif static_status == "TOO_COLD":
        status = static_status
    else:
        status = "VALID"
    return status, model_drift


def pass_fraction(result: dict, metrics: set[str]) -> tuple[float, int]:
    verdicts = [
        result["metrics"].get(metric, {}).get("verdict") for metric in metrics
    ]
    verdicts = [
        verdict for verdict in verdicts
        if verdict not in (None, "NA", "SATURATED")
    ]
    if not verdicts:
        return float("nan"), 0
    return sum(verdict == "MODEL-OK" for verdict in verdicts) / len(verdicts), len(verdicts)


def rate_seed(seed: int, rate: float) -> int:
    code = {0.25: 25, 0.5: 50, 1.0: 100, 2.0: 200, 4.0: 400}[rate]
    return int(np.random.SeedSequence([seed, code]).generate_state(1)[0])


def evaluate_one(path_string: str) -> list[dict]:
    path = Path(path_string)
    reps = load_replicates(path)
    fit_reps, eval_rep = reps[:-1], reps[-1]
    msm = fit_reversible_msm(fit_reps)
    context = prepare_reference(reps)
    matrices = {rate: scale_transition(msm["matrix"], rate) for rate in RATES}
    rows = []
    counts = stationary_counts(msm["pi"], len(eval_rep))
    target_occupancy = counts / counts.sum()
    occupancy_tv = float(0.5 * np.abs(target_occupancy - msm["pi"]).sum())
    for seed in SEEDS:
        emissions, emission_sha = fixed_emissions(msm, counts, seed)
        baseline_order = np.concatenate([values for values in emissions.values()], axis=0)
        non_temporal = evaluate_cached(baseline_order, context, "non_temporal")
        l2, n_l2 = pass_fraction(non_temporal, L2_METRICS)
        static = static_validity(baseline_order, context)
        observed_multiset_hashes = set()
        for rate in RATES:
            matrix = matrices[rate]
            stationary_residual = float(np.max(np.abs(msm["pi"] @ matrix - msm["pi"])))
            if stationary_residual > 1e-10:
                raise ValueError(
                    f"{path.stem} rate {rate}: stationary residual {stationary_residual:.3e}"
                )
            transition_distortion = float(
                np.sum(msm["pi"] * np.abs(matrix - msm["matrix"]).sum(axis=1))
            )
            states = conditioned_state_path(matrix, counts, rate_seed(seed, rate))
            generated = emit_path(emissions, states)
            observed_multiset_hashes.add(coordinate_multiset_sha(generated))
            temporal = evaluate_cached(generated, context, "temporal")
            l3, n_l3 = pass_fraction(temporal, set(TEMPORAL_METRICS))
            l4_status, model_drift = validity_with_cached_static(generated, context, static)
            empirical_matrix = empirical_transition_matrix(states, msm["k"])
            empirical_target_l1 = float(
                np.sum(target_occupancy * np.abs(empirical_matrix - matrix).sum(axis=1))
            )
            row = {
                "protein": path.stem,
                "rate_multiplier": rate,
                "seed": seed,
                "n_frames": len(generated),
                "n_microstates": msm["k"],
                "basis": msm["basis"],
                "stationary_residual": stationary_residual,
                "transition_distortion_l1": transition_distortion,
                "empirical_occupancy_tv": occupancy_tv,
                "empirical_transition_l1_to_target": empirical_target_l1,
                "state_change_fraction": float(np.mean(states[1:] != states[:-1])),
                "emission_multiset_sha256": emission_sha,
                "coordinate_multiset_sha256": coordinate_multiset_sha(generated),
                "L2_pass_fraction": l2,
                "L2_informative_metrics": n_l2,
                "L3_temporal_pass_fraction": l3,
                "L3_temporal_informative_metrics": n_l3,
                "L4_status": l4_status,
                "L4_valid": int(l4_status == "VALID"),
                "drift_ratio": model_drift,
                "postgate_kinetic_pass": (
                    float(l3 >= 0.5 and l4_status == "VALID") if n_l3 else float("nan")
                ),
            }
            for metric in sorted(TEMPORAL_METRICS):
                metric_result = temporal["metrics"].get(metric, {})
                row[f"{metric}_verdict"] = metric_result.get("verdict", "NA")
                row[f"{metric}_closure"] = metric_result.get("model_closure", float("nan"))
            rows.append(row)
        if len(observed_multiset_hashes) != 1:
            raise RuntimeError(f"{path.stem} seed {seed}: coordinate multiset changed across rates")
    return rows


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--source-dir", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=max(1, min(12, os.cpu_count() or 1)))
    parser.add_argument("--only", help="optional single protein stem for preflight")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    files = sorted(args.source_dir.glob("*.npz"))
    if args.only:
        files = [path for path in files if path.stem == args.only]
        if len(files) != 1:
            raise SystemExit(f"preflight protein {args.only!r} not found exactly once")
    if not files:
        raise SystemExit(f"no NPZ files found in {args.source_dir}")
    args.out_dir.mkdir(parents=True, exist_ok=True)

    rows = []
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futures = {pool.submit(evaluate_one, str(path)): path for path in files}
        for completed, future in enumerate(as_completed(futures), start=1):
            path = futures[future]
            try:
                rows.extend(future.result())
            except Exception as error:
                raise RuntimeError(f"{path.stem}: rate-distortion cell failed") from error
            print(f"[{completed:02d}/{len(files):02d}] {path.stem}", flush=True)
    rows.sort(key=lambda row: (row["protein"], row["rate_multiplier"], row["seed"]))

    expected_rows = len(files) * len(RATES) * len(SEEDS)
    if len(rows) != expected_rows:
        raise RuntimeError(f"expected {expected_rows} rows, found {len(rows)}")
    if any(row["stationary_residual"] > 1e-10 for row in rows):
        raise RuntimeError("stationary-distribution integrity gate failed")

    official_path = ROOT / "official_split.json"
    official = json.loads(official_path.read_text(encoding="utf-8"))
    if not args.only:
        expected_proteins = set(official["sequence_identity"]["cluster_map"])
        observed_proteins = {path.stem for path in files}
        if observed_proteins != expected_proteins:
            raise RuntimeError(
                f"official protein set mismatch: missing={sorted(expected_proteins-observed_proteins)}, "
                f"extra={sorted(observed_proteins-expected_proteins)}"
            )

    csv_path = args.out_dir / "rate_distortion_source_data.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    manifest = {
        "schema_version": "rate-distortion-control-v2",
        "status": "preflight" if args.only else "complete",
        "design": "exact-coordinate-multiset reversible MSM with rate-scaled transition operators",
        "fit_replicates": ["rep_0", "rep_1"],
        "evaluation_replicate": "rep_2",
        "rate_multipliers": list(RATES),
        "seeds": list(SEEDS),
        "coordinate_multiset_matched_within_protein_seed": True,
        "n_proteins": len(files),
        "cells_expected": expected_rows,
        "cells_verified": len(rows),
        "official_protein_set_match": not args.only,
        "production_clash_statistic": "pair_rate",
        "production_clash_abs_ceiling": CLASH_CEILING,
        "source_data": {"name": csv_path.name, "sha256": sha256(csv_path)},
        "source_files": [
            {"name": path.name, "sha256": sha256(path), "bytes": path.stat().st_size}
            for path in files
        ],
    }
    manifest_path = args.out_dir / "rate_distortion_manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print(f"Wrote {csv_path}")
    print(f"Wrote {manifest_path}")


if __name__ == "__main__":
    main()
