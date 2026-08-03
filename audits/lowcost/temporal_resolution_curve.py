#!/usr/bin/env python3
"""Reference-only temporal-resolution audit for the ATLAS 1-ns bundle.

Two estimands are kept separate:

* fixed_horizon: retain the available 100-ns physical horizon while changing
  the sampling interval;
* fixed_frames: retain 11 frames while changing the interval (1-10 ns only).

The audit uses a standard floor-coupled stand-in reference (replicate B), an
i.i.d. floor sampled from fit replicates A and B, and held-out replicate C as
the evaluation target. It does not score or rank a learned model.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from dynbench.leaderboard import scorecard
from dynbench.metrics import TEMPORAL_METRICS
from dynbench.protocol import aggregate, evaluate_protein


INTERVALS_FIXED_HORIZON = (1, 2, 4, 5, 10, 20, 50)
INTERVALS_FIXED_FRAMES = (1, 2, 4, 5, 10)
N_FLOOR_SEEDS = 20
N_BOOTSTRAP = 2000
CLASH_CEILING = 0.0007579705338954948
EXPECTED_PROTEINS = 82


def _json_safe(value):
    if isinstance(value, dict):
        return {k: _json_safe(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_json_safe(v) for v in value]
    if isinstance(value, (float, np.floating)) and not np.isfinite(value):
        return None
    if isinstance(value, np.integer):
        return int(value)
    if isinstance(value, np.floating):
        return float(value)
    return value


def _view(rep: np.ndarray, arm: str, interval: int) -> np.ndarray:
    if len(rep) != 101:
        raise ValueError(f"ATLAS curve requires 101 one-ns frames, found {len(rep)}")
    if arm == "fixed_horizon":
        return rep[::interval]
    if arm == "fixed_frames":
        stop = 10 * interval + 1
        if stop > len(rep):
            raise ValueError(f"11 frames at {interval} ns exceed the available horizon")
        result = rep[:stop:interval]
        if len(result) != 11:
            raise AssertionError((arm, interval, len(result)))
        return result
    raise KeyError(arm)


def _protein_pass(result: dict) -> int | None:
    verdicts = [result["metrics"].get(metric, {}).get("verdict")
                for metric in TEMPORAL_METRICS]
    informative = [v for v in verdicts if v not in (None, "NA", "SATURATED")]
    if not informative:
        return None
    temporal_ok = sum(v == "MODEL-OK" for v in informative) / len(informative) >= 0.5
    l4_ok = result.get("l4_validity", {}).get("status") == "VALID"
    return int(temporal_ok and l4_ok)


def _support(result: dict) -> int:
    return sum(result["metrics"].get(metric, {}).get("verdict")
               not in (None, "NA", "SATURATED") for metric in TEMPORAL_METRICS)


def _load(path: Path) -> list[np.ndarray]:
    with np.load(path, allow_pickle=False) as z:
        return [np.asarray(z[f"rep_{i}"], dtype=float) for i in range(3)]


def _run_cell(arm: str, interval: int, kind: str, seed: int | None,
              input_dir: str, out_dir: str, limit: int | None = None) -> str:
    src = Path(input_dir)
    suffix = "oracle" if kind == "oracle" else f"floor_seed{seed:02d}"
    out = Path(out_dir) / "reports" / f"{arm}_dt{interval:02d}_{suffix}.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    files = sorted(src.glob("*.npz"))
    expected = EXPECTED_PROTEINS
    if limit is not None:
        files = files[:limit]
        expected = limit
    if len(files) != expected:
        raise RuntimeError(f"expected {expected} inputs, found {len(files)}")

    per_protein = []
    expected_frames = None
    for path in files:
        native = _load(path)
        reps = [_view(rep, arm, interval) for rep in native]
        if len({len(rep) for rep in reps}) != 1:
            raise AssertionError(f"{path.stem}: unequal replicate support")
        n_frames = len(reps[0])
        if expected_frames is None:
            expected_frames = n_frames
        elif expected_frames != n_frames:
            raise AssertionError(f"{path.stem}: frame count drift")

        if kind == "oracle":
            model = reps[1].copy()
            floor_indices = None
            floor_pool_frames = None
        else:
            mix = int.from_bytes(hashlib.sha256(
                f"{arm}:{interval}:{seed}:{path.stem}".encode()).digest()[:8], "little")
            rng = np.random.default_rng(mix)
            # The production i.i.d. anchor samples the complete equilibrium fit pool
            # and only then assigns the resulting independent frames to the output
            # contract. Sampling from already downsampled references would shrink the
            # equilibrium pool and spuriously increase the oracle-to-floor gap.
            pool = np.concatenate(native[:2], axis=0)
            floor_indices = rng.integers(0, len(pool), size=n_frames)
            floor_pool_frames = len(pool)
            model = pool[floor_indices]

        result = evaluate_protein(
            path.stem,
            model,
            reps[2],
            replicates=reps,
            n_modes=10,
            seed=0,
            ordered=True,
            validity_options={
                "clash_statistic": "pair_rate",
                "clash_abs_ceiling": CLASH_CEILING,
            },
        )
        result["resolution_contract"] = {
            "arm": arm,
            "interval_ns": interval,
            "frames": n_frames,
            "horizon_ns": (n_frames - 1) * interval,
            "role": kind,
            "floor_seed": seed,
            "fit_replicates": ["rep_0", "rep_1"],
            "stand_in_reference": "rep_1" if kind == "oracle" else None,
            "evaluation_replicate": "rep_2",
            "floor_pool_view": ("native_1ns_fit_replicates"
                                if kind == "floor" else None),
            "floor_pool_frames": floor_pool_frames,
            "floor_sample_index_min": (int(floor_indices.min())
                                       if floor_indices is not None else None),
            "floor_sample_index_max": (int(floor_indices.max())
                                       if floor_indices is not None else None),
            "floor_sample_indices_sha256": (
                hashlib.sha256(np.asarray(floor_indices, dtype=np.int64).tobytes()).hexdigest()
                if floor_indices is not None else None
            ),
        }
        per_protein.append(result)

    payload = {
        "schema": "atlas-temporal-resolution-cell-v1",
        "arm": arm,
        "interval_ns": interval,
        "kind": kind,
        "seed": seed,
        "coverage": len(per_protein),
        "frames": expected_frames,
        "horizon_ns": (expected_frames - 1) * interval,
        "scorecard": scorecard(per_protein),
        "summary": aggregate(per_protein),
        "per_protein": per_protein,
    }
    out.write_text(json.dumps(_json_safe(payload), indent=2, allow_nan=False),
                   encoding="utf-8")
    return str(out)


def _bootstrap_gap(oracle: np.ndarray, floors: np.ndarray,
                   seed: int = 0) -> tuple[float, float, float, int]:
    # oracle: proteins; floors: floor_seed x proteins. Missing values are NaN.
    rng = np.random.default_rng(seed)
    n_seeds, n_proteins = floors.shape
    draws = []
    undefined = 0
    for _ in range(N_BOOTSTRAP):
        pidx = rng.integers(0, n_proteins, n_proteins)
        sidx = rng.integers(0, n_seeds, n_seeds)
        o = np.nanmean(oracle[pidx])
        f = np.nanmean(floors[np.ix_(sidx, pidx)])
        if not np.isfinite(o - f):
            undefined += 1
        else:
            draws.append(float(o - f))
    point = float(np.nanmean(oracle) - np.nanmean(floors))
    lo, hi = np.quantile(draws, [0.025, 0.975])
    return point, float(lo), float(hi), undefined


def analyse(out_dir: Path) -> dict:
    rows = []
    protein_rows = []
    for arm, intervals in (("fixed_horizon", INTERVALS_FIXED_HORIZON),
                           ("fixed_frames", INTERVALS_FIXED_FRAMES)):
        for interval in intervals:
            oracle_report = json.loads((out_dir / "reports" /
                f"{arm}_dt{interval:02d}_oracle.json").read_text(encoding="utf-8"))
            floor_reports = [json.loads((out_dir / "reports" /
                f"{arm}_dt{interval:02d}_floor_seed{s:02d}.json").read_text(
                    encoding="utf-8")) for s in range(N_FLOOR_SEEDS)]
            names = [p["name"] for p in oracle_report["per_protein"]]
            if any([p["name"] for p in r["per_protein"]] != names for r in floor_reports):
                raise RuntimeError(f"{arm} {interval}: protein order mismatch")

            oracle_pass = np.asarray([
                np.nan if _protein_pass(p) is None else _protein_pass(p)
                for p in oracle_report["per_protein"]], dtype=float)
            floor_pass = np.asarray([[
                np.nan if _protein_pass(p) is None else _protein_pass(p)
                for p in r["per_protein"]] for r in floor_reports], dtype=float)
            point, lo, hi, undefined = _bootstrap_gap(oracle_pass, floor_pass,
                                                       seed=interval + (100 if arm == "fixed_frames" else 0))
            support = np.asarray([_support(p) for p in oracle_report["per_protein"]])
            card_o = oracle_report["scorecard"]
            floor_rates = np.nanmean(floor_pass, axis=1)
            row = {
                "arm": arm,
                "interval_ns": interval,
                "frames": oracle_report["frames"],
                "horizon_ns": oracle_report["horizon_ns"],
                "n_proteins": len(names),
                "n_floor_seeds": N_FLOOR_SEEDS,
                "oracle_kinetic_pass": float(np.nanmean(oracle_pass)),
                "floor_kinetic_pass_mean": float(np.nanmean(floor_pass)),
                "floor_kinetic_pass_min": float(np.nanmin(floor_rates)),
                "floor_kinetic_pass_max": float(np.nanmax(floor_rates)),
                "oracle_minus_floor": point,
                "gap_ci95_lo": lo,
                "gap_ci95_hi": hi,
                "bootstrap_draws": N_BOOTSTRAP,
                "bootstrap_undefined": undefined,
                "oracle_L3_temporal": card_o["L3_temporal"]["pass_informative"],
                "informative_metrics_median": float(np.median(support)),
                "informative_metrics_p10": float(np.quantile(support, 0.1)),
                "resolved_at_gap_0.30_support_3": bool(
                    point >= 0.30 and lo > 0 and np.median(support) >= 3),
            }
            rows.append(row)
            for i, name in enumerate(names):
                floor_values = floor_pass[:, i]
                floor_mean = (float(np.nanmean(floor_values))
                              if np.isfinite(floor_values).any() else None)
                protein_rows.append({
                    "arm": arm,
                    "interval_ns": interval,
                    "protein": name,
                    "oracle_pass": None if np.isnan(oracle_pass[i]) else int(oracle_pass[i]),
                    "floor_pass_mean": floor_mean,
                    "informative_metrics": int(support[i]),
                })

    payload = {
        "schema": "atlas-temporal-resolution-curve-v1",
        "claim_boundary": (
            "Reference-only audit on ATLAS 101-frame, 1-ns trajectories. It maps the "
            "tested grid and does not establish a universal temporal-resolution cutoff."
        ),
        "roles": {
            "fit_replicates": ["rep_0", "rep_1"],
            "floor_pool": "complete native 1-ns rep_0 and rep_1 before temporal downsampling",
            "stand_in_reference": "rep_1 (floor-coupled)",
            "evaluation": "rep_2",
        },
        "rows": rows,
        "per_protein": protein_rows,
    }
    (out_dir / "temporal_resolution_curve.json").write_text(
        json.dumps(_json_safe(payload), indent=2, allow_nan=False), encoding="utf-8")
    return payload


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input-dir", type=Path, required=True,
                        help="one 82-protein submission directory carrying rep_0..rep_2")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--plan", action="store_true")
    parser.add_argument("--smoke", action="store_true",
                        help="run one fixed-horizon 1-ns oracle protein")
    parser.add_argument("--smoke-floor-dt10", action="store_true",
                        help=("run one 10-ns fixed-horizon floor protein and "
                              "verify native-pool sampling provenance"))
    parser.add_argument("--analyse-only", action="store_true",
                        help="verify and aggregate the existing 252 cell reports")
    args = parser.parse_args()

    coverage = len(list(args.input_dir.glob("*.npz")))
    cells = []
    for arm, intervals in (("fixed_horizon", INTERVALS_FIXED_HORIZON),
                           ("fixed_frames", INTERVALS_FIXED_FRAMES)):
        for interval in intervals:
            cells.append((arm, interval, "oracle", None))
            cells.extend((arm, interval, "floor", seed) for seed in range(N_FLOOR_SEEDS))
    print(json.dumps({"coverage": coverage, "cells": len(cells),
                      "workers": args.workers, "fixed_horizon": INTERVALS_FIXED_HORIZON,
                      "fixed_frames": INTERVALS_FIXED_FRAMES}, indent=2))
    if coverage != EXPECTED_PROTEINS:
        raise SystemExit(f"expected {EXPECTED_PROTEINS} proteins, found {coverage}")
    if args.plan:
        return

    if args.analyse_only:
        expected_reports = len(cells)
        observed_reports = len(list((args.out / "reports").glob("*.json")))
        if observed_reports != expected_reports:
            raise SystemExit(
                f"expected {expected_reports} reports, found {observed_reports}"
            )
        payload = analyse(args.out)
        marker = {
            "schema": payload["schema"],
            "cells_expected": expected_reports,
            "cells_verified": expected_reports,
            "all_proteins": EXPECTED_PROTEINS,
            "model_outputs_scored": False,
            "frozen_scorecard_modified": False,
        }
        (args.out / "complete.json").write_text(
            json.dumps(marker, indent=2) + "\n", encoding="utf-8"
        )
        print(json.dumps(payload["rows"], indent=2))
        return

    if args.smoke:
        print(_run_cell("fixed_horizon", 1, "oracle", None,
                        str(args.input_dir), str(args.out), limit=1))
        return

    if args.smoke_floor_dt10:
        report_path = Path(_run_cell(
            "fixed_horizon", 10, "floor", 0,
            str(args.input_dir), str(args.out), limit=1,
        ))
        report = json.loads(report_path.read_text(encoding="utf-8"))
        if report.get("frames") != 11 or report.get("coverage") != 1:
            raise RuntimeError("10-ns floor smoke emitted the wrong support")
        contract = report["per_protein"][0]["resolution_contract"]
        expected = {
            "floor_pool_view": "native_1ns_fit_replicates",
            "floor_pool_frames": 202,
            "evaluation_replicate": "rep_2",
        }
        observed = {key: contract.get(key) for key in expected}
        if observed != expected:
            raise RuntimeError(f"10-ns floor smoke provenance mismatch: {observed}")
        if contract.get("floor_sample_index_max", -1) < 22:
            raise RuntimeError(
                "10-ns floor smoke did not prove sampling beyond the old "
                "downsampled 22-frame pool"
            )
        print(json.dumps({
            "status": "PASS",
            "report": str(report_path),
            "frames": report["frames"],
            "floor_pool_frames": contract["floor_pool_frames"],
            "floor_sample_index_min": contract["floor_sample_index_min"],
            "floor_sample_index_max": contract["floor_sample_index_max"],
            "evaluation_replicate": contract["evaluation_replicate"],
            "floor_sample_indices_sha256": contract["floor_sample_indices_sha256"],
        }, indent=2))
        return

    args.out.mkdir(parents=True, exist_ok=True)
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
    os.environ.setdefault("MKL_NUM_THREADS", "1")
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        future_map = {
            pool.submit(_run_cell, arm, interval, kind, seed,
                        str(args.input_dir), str(args.out)): (arm, interval, kind, seed)
            for arm, interval, kind, seed in cells
        }
        for future in as_completed(future_map):
            print("complete", future_map[future], future.result(), flush=True)

    payload = analyse(args.out)
    marker = {
        "schema": payload["schema"],
        "cells_expected": len(cells),
        "cells_verified": len(cells),
        "all_proteins": EXPECTED_PROTEINS,
        "model_outputs_scored": False,
        "frozen_scorecard_modified": False,
    }
    (args.out / "complete.json").write_text(json.dumps(marker, indent=2), encoding="utf-8")
    print(json.dumps(payload["rows"], indent=2))


if __name__ == "__main__":
    main()
