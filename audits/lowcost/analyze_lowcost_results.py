#!/usr/bin/env python3
"""Independently verify the low-cost post hoc audits from raw reports."""
from __future__ import annotations

import argparse
import hashlib
import json
import re
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from dynbench.metrics import TEMPORAL_METRICS


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def protein_pass(result: dict) -> float:
    verdicts = [result["metrics"].get(metric, {}).get("verdict")
                for metric in TEMPORAL_METRICS]
    informative = [v for v in verdicts if v not in (None, "NA", "SATURATED")]
    if not informative:
        return np.nan
    temporal = sum(v == "MODEL-OK" for v in informative) / len(informative) >= 0.5
    valid = result.get("l4_validity", {}).get("status") == "VALID"
    return float(temporal and valid)


def support(result: dict) -> int:
    return sum(result["metrics"].get(metric, {}).get("verdict")
               not in (None, "NA", "SATURATED") for metric in TEMPORAL_METRICS)


def bootstrap_gap(oracle: np.ndarray, floors: np.ndarray, seed: int,
                  draws: int = 2000) -> tuple[float, float, float, int]:
    rng = np.random.default_rng(seed)
    n_seeds, n_proteins = floors.shape
    values = []
    undefined = 0
    for _ in range(draws):
        proteins = rng.integers(0, n_proteins, n_proteins)
        seeds = rng.integers(0, n_seeds, n_seeds)
        value = np.nanmean(oracle[proteins]) - np.nanmean(
            floors[np.ix_(seeds, proteins)])
        if np.isfinite(value):
            values.append(float(value))
        else:
            undefined += 1
    point = float(np.nanmean(oracle) - np.nanmean(floors))
    lo, hi = np.quantile(values, (0.025, 0.975))
    return point, float(lo), float(hi), undefined


def verify_manifest(root: Path) -> dict:
    marker = json.loads((root / "complete.json").read_text(encoding="utf-8"))
    mismatches = []
    for rel, expected in marker["artifacts"].items():
        path = root / rel
        if (not path.is_file() or path.stat().st_size != expected["bytes"]
                or sha256(path) != expected["sha256"]):
            mismatches.append(rel)
    if mismatches:
        raise RuntimeError(f"completion-manifest mismatches: {mismatches[:10]}")
    return {"artifacts_verified": len(marker["artifacts"]),
            "completion_marker_sha256": sha256(root / "complete.json")}


def verify_model_order(root: Path) -> list[dict]:
    report_dir = root / "model_order_stress" / "reports"
    reports = [json.loads(p.read_text(encoding="utf-8"))
               for p in sorted(report_dir.glob("*.json"))]
    if len(reports) != 30:
        raise RuntimeError(f"expected 30 model-order reports, found {len(reports)}")
    groups: dict[str, list[dict]] = defaultdict(list)
    for report in reports:
        groups[report["model"]].append(report)
    output = []
    for model, rows in sorted(groups.items()):
        rows.sort(key=lambda x: x["seed"])
        if [r["seed"] for r in rows] != list(range(10)):
            raise RuntimeError(f"{model}: seed coverage is incomplete")
        selected = {x["protein"]: x["selected_frames_sha256"]
                    for x in rows[0]["provenance"]}
        for row in rows:
            if ({x["protein"]: x["selected_frames_sha256"]
                 for x in row["provenance"]} != selected):
                raise RuntimeError(f"{model}: selected frame set changed across seeds")
            if row["direct_copy_fingerprint_matches"]:
                raise RuntimeError(f"{model}: exact reference fingerprint match detected")
        for protein in selected:
            permutations = {
                next(x["permutation_sha256"] for x in row["provenance"]
                     if x["protein"] == protein) for row in rows
            }
            if len(permutations) != 10:
                raise RuntimeError(f"{model}/{protein}: duplicate permutation")
        l2 = np.asarray([r["scorecard"]["L2"]["pass_informative"] for r in rows])
        temporal = np.asarray([
            r["scorecard"]["L3_temporal"]["pass_informative"] for r in rows])
        if np.ptp(l2) > 1e-14:
            raise RuntimeError(f"{model}: L2 changed across synthetic orders")
        output.append({
            "model": model,
            "n_proteins": rows[0]["coverage"],
            "input_coverage": rows[0]["input_coverage"],
            "n_excluded_low_support": len(rows[0]["excluded_low_support"]),
            "L2": float(l2[0]),
            "L3_temporal_mean": float(np.mean(temporal)),
            "L3_temporal_min": float(np.min(temporal)),
            "L3_temporal_max": float(np.max(temporal)),
        })
    return output


def verify_curve(root: Path) -> list[dict]:
    curve_root = root / "temporal_resolution_curve"
    reported = json.loads((curve_root / "temporal_resolution_curve.json")
                          .read_text(encoding="utf-8"))
    expected_rows = {(r["arm"], r["interval_ns"]): r for r in reported["rows"]}
    report_dir = curve_root / "reports"
    pattern = re.compile(r"(fixed_horizon|fixed_frames)_dt(\d+)_oracle\.json")
    output = []
    for oracle_path in sorted(report_dir.glob("*_oracle.json")):
        match = pattern.fullmatch(oracle_path.name)
        if not match:
            raise RuntimeError(f"unrecognised oracle report: {oracle_path.name}")
        arm, interval_text = match.groups()
        interval = int(interval_text)
        oracle_report = json.loads(oracle_path.read_text(encoding="utf-8"))
        floors = [json.loads((report_dir /
                  f"{arm}_dt{interval:02d}_floor_seed{seed:02d}.json")
                  .read_text(encoding="utf-8")) for seed in range(20)]
        for floor_report in floors:
            for protein in floor_report["per_protein"]:
                contract = protein.get("resolution_contract", {})
                if contract.get("floor_pool_view") != "native_1ns_fit_replicates":
                    raise RuntimeError(f"{arm}/{interval}: wrong floor pool view")
                if contract.get("floor_pool_frames") != 202:
                    raise RuntimeError(f"{arm}/{interval}: wrong floor pool size")
                if len(contract.get("floor_sample_indices_sha256", "")) != 64:
                    raise RuntimeError(f"{arm}/{interval}: missing floor index hash")
        names = [p["name"] for p in oracle_report["per_protein"]]
        if any([p["name"] for p in row["per_protein"]] != names for row in floors):
            raise RuntimeError(f"{arm}/{interval}: protein order mismatch")
        oracle = np.asarray([protein_pass(p) for p in oracle_report["per_protein"]])
        floor = np.asarray([[protein_pass(p) for p in row["per_protein"]]
                            for row in floors])
        seed = interval + (100 if arm == "fixed_frames" else 0)
        point, lo, hi, undefined = bootstrap_gap(oracle, floor, seed)
        informative = np.asarray([support(p) for p in oracle_report["per_protein"]])
        reference = expected_rows[(arm, interval)]
        observed = (point, lo, hi, undefined, float(np.median(informative)))
        expected = (reference["oracle_minus_floor"], reference["gap_ci95_lo"],
                    reference["gap_ci95_hi"], reference["bootstrap_undefined"],
                    reference["informative_metrics_median"])
        if not np.allclose(observed[:3], expected[:3], rtol=0, atol=1e-12):
            raise RuntimeError(f"{arm}/{interval}: gap mismatch {observed} != {expected}")
        if observed[3:] != expected[3:]:
            raise RuntimeError(f"{arm}/{interval}: support mismatch {observed} != {expected}")
        output.append({
            "arm": arm,
            "interval_ns": interval,
            "frames": oracle_report["frames"],
            "horizon_ns": oracle_report["horizon_ns"],
            "oracle_minus_floor": point,
            "gap_ci95_lo": lo,
            "gap_ci95_hi": hi,
            "informative_metrics_median": float(np.median(informative)),
            "resolved": bool(reference["resolved_at_gap_0.30_support_3"]),
        })
    if len(output) != 12:
        raise RuntimeError(f"expected 12 curve conditions, found {len(output)}")
    return output


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    payload = {
        "schema": "dynbench-lowcost-independent-verification-v1",
        "manifest": verify_manifest(args.root),
        "model_order_stress": verify_model_order(args.root),
        "temporal_resolution_curve": verify_curve(args.root),
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(payload, indent=2))


if __name__ == "__main__":
    main()
