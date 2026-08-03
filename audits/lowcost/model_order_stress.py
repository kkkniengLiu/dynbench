#!/usr/bin/env python3
"""Synthetic-order stress test for learned ensemble-generator outputs.

This is a counterfactual audit, not a kinetic evaluation of ensemble models. For
each protein, a deterministic 100-frame subset is frozen once and the exact same
frames are assigned several random synthetic orders under a 1-ns audit clock.
Layer-2 quantities must remain invariant. Temporal Layer 3 is then inspected to
ask whether a learned conformational ensemble acquires kinetic evidence merely by
being written as an ordered array.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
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


MODELS = {
    "bioemu": 82,
    "p2dflow": 65,
    "str2str": 82,
}
DEFAULT_N_FRAMES = 50
CLASH_CEILING = 0.0007579705338954948


def _sha(array: np.ndarray) -> str:
    a = np.ascontiguousarray(array)
    return hashlib.sha256(a.view(np.uint8)).hexdigest()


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


def _fixed_indices(n: int, n_frames: int) -> np.ndarray:
    if n < n_frames:
        raise ValueError(f"requires at least {n_frames} model frames, found {n}")
    idx = np.linspace(0, n - 1, n_frames, dtype=np.int64)
    if len(np.unique(idx)) != n_frames:
        raise AssertionError("deterministic frame selection contains duplicates")
    return idx


def _distance_fingerprints(coords: np.ndarray, n_pairs: int = 64) -> set[bytes]:
    """Rigid-body-invariant fingerprints for detecting exact frame reuse.

    This is deliberately an exact-copy check, not a nearest-neighbour novelty
    metric. Distances are rounded to 1e-4 A before hashing.
    """
    n_res = coords.shape[1]
    if n_res < 2:
        return set()
    rng = np.random.default_rng(137 + n_res)
    pairs: set[tuple[int, int]] = set()
    while len(pairs) < min(n_pairs, n_res * (n_res - 1) // 2):
        i, j = sorted(rng.choice(n_res, 2, replace=False).tolist())
        pairs.add((i, j))
    ij = np.asarray(sorted(pairs), dtype=int)
    d = np.linalg.norm(coords[:, ij[:, 0]] - coords[:, ij[:, 1]], axis=-1)
    q = np.round(d, 4).astype("<f4", copy=False)
    return {hashlib.sha256(np.ascontiguousarray(row).view(np.uint8)).digest()
            for row in q}


def _load_npz(path: Path) -> dict[str, np.ndarray | bool]:
    with np.load(path, allow_pickle=False) as z:
        required = {"model_ca", "ref_ca", "rep_0", "rep_1", "rep_2"}
        missing = required.difference(z.files)
        if missing:
            raise KeyError(f"{path}: missing {sorted(missing)}")
        return {k: z[k] for k in required}


def _run_cell(model: str, seed: int, input_root: str, out_root: str,
              n_frames: int, limit: int | None = None) -> str:
    src = Path(input_root) / model
    out = Path(out_root) / "reports" / f"{model}_seed{seed:02d}.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    per_protein = []
    provenance = []
    direct_copy_frames = 0
    total_selected_frames = 0

    files = sorted(src.glob("*.npz"))
    expected = MODELS[model]
    if limit is not None:
        files = files[:limit]
        expected = limit
    if len(files) != expected:
        raise RuntimeError(f"{model}: expected {expected} files, found {len(files)}")
    eligible = []
    excluded_low_support = []
    for path in files:
        with np.load(path, allow_pickle=False) as z:
            native_frames = int(len(z["model_ca"]))
        if native_frames < n_frames:
            excluded_low_support.append({"protein": path.stem,
                                         "native_model_frames": native_frames})
        else:
            eligible.append(path)
    if len(eligible) < math.ceil(0.8 * expected):
        raise RuntimeError(
            f"{model}: only {len(eligible)}/{expected} proteins support {n_frames} frames"
        )
    files = eligible

    for path in files:
        arrays = _load_npz(path)
        model_ca = np.asarray(arrays["model_ca"], dtype=float)
        reps = [np.asarray(arrays[f"rep_{i}"], dtype=float) for i in range(3)]
        idx = _fixed_indices(len(model_ca), n_frames)
        fixed = model_ca[idx]
        # Seed is mixed with the protein name so every protein gets an independent
        # permutation while remaining byte-reproducible.
        mix = int.from_bytes(hashlib.sha256(f"{seed}:{path.stem}".encode()).digest()[:8],
                             "little")
        perm = np.random.default_rng(mix).permutation(n_frames)
        ordered = fixed[perm]

        ref_fingerprints = _distance_fingerprints(np.concatenate(reps, axis=0))
        model_fingerprints = _distance_fingerprints(fixed)
        copied = len(model_fingerprints.intersection(ref_fingerprints))
        direct_copy_frames += copied
        total_selected_frames += n_frames

        result = evaluate_protein(
            path.stem,
            ordered,
            np.asarray(arrays["ref_ca"], dtype=float),
            replicates=reps,
            n_modes=10,
            seed=0,  # anchors stay fixed; only the learned-output order changes
            ordered=True,
            validity_options={
                "clash_statistic": "pair_rate",
                "clash_abs_ceiling": CLASH_CEILING,
            },
        )
        result["time_contract"] = {
            "time_semantics": "synthetic_audit_only",
            "frame_dt_ns": 1.0,
            "native_model_frames": int(len(model_ca)),
            "audited_frames": n_frames,
        }
        result["order_stress"] = {
            "selected_indices_sha256": _sha(idx),
            "selected_frames_sha256": _sha(fixed),
            "permutation_sha256": _sha(perm),
            "ordered_frames_sha256": _sha(ordered),
            "exact_reference_fingerprint_matches": copied,
        }
        per_protein.append(result)
        provenance.append({"protein": path.stem,
                           **result["order_stress"]})

    payload = {
        "schema": "learned-ensemble-synthetic-order-v1",
        "claim_boundary": (
            "Counterfactual stress test under a synthetic 1-ns clock; not a kinetic "
            "evaluation of the source ensemble generator and not a leaderboard row."
        ),
        "model": model,
        "seed": seed,
        "input_coverage": expected,
        "coverage": len(per_protein),
        "excluded_low_support": excluded_low_support,
        "selected_frames_per_protein": n_frames,
        "direct_copy_fingerprint_matches": direct_copy_frames,
        "selected_frames_total": total_selected_frames,
        "scorecard": scorecard(per_protein),
        "summary": aggregate(per_protein),
        "provenance": provenance,
        "per_protein": per_protein,
    }
    out.write_text(json.dumps(_json_safe(payload), indent=2, allow_nan=False),
                   encoding="utf-8")
    return str(out)


def _raw_non_temporal(report: dict) -> dict[tuple[str, str], float | None]:
    rows = {}
    for protein in report["per_protein"]:
        for metric, values in protein["metrics"].items():
            if metric not in TEMPORAL_METRICS:
                value = values.get("model_raw")
                rows[(protein["name"], metric)] = (
                    None if value is None or not np.isfinite(value) else float(value)
                )
    return rows


def analyse(out_root: Path, seeds: list[int], n_frames: int) -> dict:
    result_rows = []
    for model in MODELS:
        reports = [json.loads((out_root / "reports" / f"{model}_seed{s:02d}.json")
                              .read_text(encoding="utf-8")) for s in seeds]
        reference_raw = _raw_non_temporal(reports[0])
        reference_selected = {
            x["protein"]: x["selected_frames_sha256"] for x in reports[0]["provenance"]
        }
        for report in reports[1:]:
            if _raw_non_temporal(report) != reference_raw:
                raise RuntimeError(f"{model}: a non-temporal raw metric changed across orders")
            selected = {x["protein"]: x["selected_frames_sha256"]
                        for x in report["provenance"]}
            if selected != reference_selected:
                raise RuntimeError(f"{model}: selected frame multiset changed across seeds")

        for report in reports:
            card = report["scorecard"]
            result_rows.append({
                "model": model,
                "seed": report["seed"],
                "n_proteins": report["coverage"],
                "input_coverage": report["input_coverage"],
                "n_excluded_low_support": len(report["excluded_low_support"]),
                "L2": card["L2"]["pass_informative"],
                "L3_temporal": card["L3_temporal"]["pass_informative"],
                "L4_valid": card["L4"]["valid"],
                "kinetic_pass_diagnostic": card["real_dynamics_pass"],
                "direct_copy_fingerprint_matches": report[
                    "direct_copy_fingerprint_matches"],
                "selected_frames_total": report["selected_frames_total"],
            })

    summary = []
    for model in MODELS:
        rows = [r for r in result_rows if r["model"] == model]
        rec = {"model": model, "n_proteins": rows[0]["n_proteins"],
               "input_coverage": rows[0]["input_coverage"],
               "n_excluded_low_support": rows[0]["n_excluded_low_support"],
               "n_order_seeds": len(rows)}
        for key in ("L2", "L3_temporal", "L4_valid", "kinetic_pass_diagnostic"):
            vals = np.asarray([r[key] for r in rows], dtype=float)
            rec[f"{key}_mean"] = float(np.nanmean(vals))
            rec[f"{key}_min"] = float(np.nanmin(vals))
            rec[f"{key}_max"] = float(np.nanmax(vals))
        rec["direct_copy_fingerprint_matches"] = max(
            r["direct_copy_fingerprint_matches"] for r in rows)
        rec["selected_frames_total"] = rows[0]["selected_frames_total"]
        summary.append(rec)

    payload = {
        "schema": "learned-ensemble-synthetic-order-summary-v1",
        "claim_boundary": (
            "Synthetic-order stress test only. The ensemble models remain unordered by "
            "task in the frozen scorecard; no value here replaces NA or enters a ranking."
        ),
        "seeds": seeds,
        "selected_frames_per_protein": n_frames,
        "summary": summary,
        "per_seed": result_rows,
    }
    (out_root / "model_order_stress_summary.json").write_text(
        json.dumps(payload, indent=2, allow_nan=False), encoding="utf-8")
    return payload


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input-root", type=Path, required=True,
                        help="directory containing bioemu/, p2dflow/ and str2str/")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--seeds", type=int, default=10)
    parser.add_argument("--workers", type=int, default=6)
    parser.add_argument("--frames", type=int, default=DEFAULT_N_FRAMES,
                        help="common frame budget; must not exceed any input trajectory")
    parser.add_argument("--plan", action="store_true")
    parser.add_argument("--smoke", choices=tuple(MODELS),
                        help="run one protein for one model through the production cell")
    args = parser.parse_args()
    seeds = list(range(args.seeds))

    plan = {model: len(list((args.input_root / model).glob("*.npz"))) for model in MODELS}
    frame_support = {}
    for model in MODELS:
        counts = []
        for path in sorted((args.input_root / model).glob("*.npz")):
            with np.load(path, allow_pickle=False) as z:
                counts.append(int(len(z["model_ca"])))
        frame_support[model] = {
            "min": min(counts),
            "median": float(np.median(counts)),
            "max": max(counts),
            "n_below_common_budget": sum(x < args.frames for x in counts),
        }
    print(json.dumps({"models": plan, "frame_support": frame_support,
                      "common_frame_budget": args.frames, "seeds": seeds,
                      "cells": len(MODELS) * len(seeds), "workers": args.workers}, indent=2))
    if plan != MODELS:
        raise SystemExit(f"input coverage mismatch: {plan} != {MODELS}")
    sparse = {m: x["n_below_common_budget"] for m, x in frame_support.items()
              if len(list((args.input_root / m).glob("*.npz"))) - x["n_below_common_budget"]
              < math.ceil(0.8 * MODELS[m])}
    if sparse:
        raise SystemExit(f"fewer than 80% of inputs meet the common frame budget: {sparse}")
    if args.plan:
        return

    if args.smoke:
        print(_run_cell(args.smoke, 0, str(args.input_root), str(args.out),
                        args.frames, limit=1))
        return

    args.out.mkdir(parents=True, exist_ok=True)
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
    os.environ.setdefault("MKL_NUM_THREADS", "1")
    jobs = [(m, s) for m in MODELS for s in seeds]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futures = {pool.submit(_run_cell, m, s, str(args.input_root), str(args.out),
                               args.frames): (m, s)
                   for m, s in jobs}
        for future in as_completed(futures):
            model, seed = futures[future]
            print(f"complete {model} seed={seed}: {future.result()}", flush=True)

    payload = analyse(args.out, seeds, args.frames)
    marker = {
        "schema": payload["schema"],
        "cells_expected": len(jobs),
        "cells_verified": len(jobs),
        "selected_frames_per_protein": args.frames,
        "all_non_temporal_raw_invariant": True,
        "frozen_scorecard_modified": False,
    }
    (args.out / "complete.json").write_text(json.dumps(marker, indent=2), encoding="utf-8")
    print(json.dumps(payload["summary"], indent=2))


if __name__ == "__main__":
    main()
