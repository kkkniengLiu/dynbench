#!/usr/bin/env python3
"""Post hoc leave-one-family-out sensitivity for Lockbox-36 PBC-v2.

The analysis replays stored verdicts only. It does not rescore trajectories or
change the frozen benchmark. Metric families are fixed in this file before the
script reads any result and are removed as complete groups, never searched for
an outcome-favouring subset.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

BOOTSTRAP_DRAWS = 2000
BOOTSTRAP_SEED = 0
FLOOR_SEEDS = list(range(20))
PASS_VERDICTS = {"MODEL-OK"}
NON_INFORMATIVE = {None, "NA", "SATURATED"}
FAMILIES = {
    "timescale": ["timescale_logcorr", "timescale_logw1"],
    "autocorrelation": ["tacf_w1"],
    "transition_mfpt": ["transition_matrix_l1", "mfpt_logw1"],
    "directional_vamp": ["dir_predict_r2_absdiff", "vamp2_reldiff"],
}
ALL_METRICS = [metric for family in FAMILIES.values() for metric in family]


def percentile(values: list[float]) -> list[float]:
    return [float(x) for x in np.percentile(np.asarray(values, dtype=float), [2.5, 97.5])]


def load_reports(root: Path, arm: str, expected: int) -> dict[str, dict]:
    paths = sorted((root / "reports" / arm).glob("*.json"))
    if len(paths) != expected:
        raise RuntimeError(f"{arm}: expected {expected} reports, found {len(paths)}")
    records = {}
    for path in paths:
        record = json.loads(path.read_text(encoding="utf-8"))
        candidate = record["candidate_id"]
        if candidate in records:
            raise RuntimeError(f"{arm}: duplicate candidate {candidate}")
        records[candidate] = record
    return records


def temporal_outcome(report: dict, metrics: list[str]) -> dict:
    verdicts = [report.get("metrics", {}).get(metric, {}).get("verdict") for metric in metrics]
    informative = [value for value in verdicts if value not in NON_INFORMATIVE]
    l4_valid = report.get("l4_validity", {}).get("status") == "VALID"
    if not informative:
        return {
            "post_gate_pass": None,
            "temporal_pass_fraction": None,
            "n_informative_temporal_metrics": 0,
            "l4_valid": l4_valid,
        }
    temporal_fraction = sum(value in PASS_VERDICTS for value in informative) / len(informative)
    return {
        "post_gate_pass": float(temporal_fraction >= 0.5 and l4_valid),
        "temporal_pass_fraction": float(temporal_fraction),
        "n_informative_temporal_metrics": len(informative),
        "l4_valid": l4_valid,
    }


def broad_arm(records: dict[str, dict], key: str, metrics: list[str], seed: int | None = None) -> dict:
    out = {}
    for candidate, record in records.items():
        report = record["reports"][key]
        if seed is not None:
            report = report[seed]
        out[candidate] = temporal_outcome(report, metrics)
    return out


def aggregate_windows(rows: list[dict]) -> dict:
    informative = [row for row in rows if row["post_gate_pass"] is not None]
    if not informative:
        post_gate = None
        temporal_fraction = None
    else:
        post_gate = float(np.mean([row["post_gate_pass"] for row in informative]))
        temporal_fraction = float(np.mean([row["temporal_pass_fraction"] for row in informative]))
    counts = [row["n_informative_temporal_metrics"] for row in rows]
    return {
        "post_gate_pass": post_gate,
        "temporal_pass_fraction": temporal_fraction,
        "n_informative_temporal_metrics": float(np.median(counts)) if counts else 0.0,
        "l4_valid": bool(rows[0]["l4_valid"]) if rows else False,
        "windows_total": len(rows),
        "windows_informative": len(informative),
    }


def deep_arm(records: dict[str, dict], key: str, metrics: list[str], seed: int | None = None) -> dict:
    out = {}
    for candidate, record in records.items():
        rows = []
        for window in record["windows"]:
            report = window[key]
            if seed is not None:
                report = report[seed]
            rows.append(temporal_outcome(report, metrics))
        out[candidate] = aggregate_windows(rows)
    return out


def common_names(*arms: dict[str, dict]) -> list[str]:
    names = set.intersection(*(set(arm) for arm in arms))
    return sorted(
        name for name in names
        if all(arm[name]["post_gate_pass"] is not None for arm in arms)
    )


def vector(arm: dict[str, dict], names: list[str]) -> np.ndarray:
    return np.asarray([arm[name]["post_gate_pass"] for name in names], dtype=float)


def summarize(reference: dict, floors: list[dict], confrover: dict, mdgen: dict) -> dict:
    names = common_names(reference, confrover, mdgen, *floors)
    reference_values = vector(reference, names)
    conf_values = vector(confrover, names)
    mdgen_values = vector(mdgen, names)
    floor_values = np.asarray([vector(floor, names) for floor in floors])

    reference_point = float(reference_values.mean())
    floor_point = float(floor_values.mean())
    conf_point = float(conf_values.mean())
    mdgen_point = float(mdgen_values.mean())
    gap_point = reference_point - floor_point
    difference_point = conf_point - mdgen_point

    rng = np.random.default_rng(BOOTSTRAP_SEED)
    gap_draws = []
    difference_draws = []
    for _ in range(BOOTSTRAP_DRAWS):
        pidx = rng.integers(0, len(names), len(names))
        sidx = rng.integers(0, len(floors), len(floors))
        gap_draws.append(
            float(reference_values[pidx].mean()
                  - floor_values[np.ix_(sidx, pidx)].mean())
        )
        difference_draws.append(float(np.mean(conf_values[pidx] - mdgen_values[pidx])))

    support = [reference[name]["n_informative_temporal_metrics"] for name in names]
    median_support = float(np.median(support)) if support else 0.0
    gap_ci = percentile(gap_draws)
    resolved = bool(gap_point >= 0.30 and gap_ci[0] > 0 and median_support >= 3)
    return {
        "n_common_proteins": len(names),
        "candidate_ids": names,
        "reference_pass": reference_point,
        "iid_floor_mean": floor_point,
        "reference_minus_floor": {"point": gap_point, "ci95": gap_ci},
        "median_reference_informative_metrics": median_support,
        "primary_contract_resolved": resolved,
        "confrover_pass": conf_point,
        "mdgen_pass": mdgen_point,
        "confrover_minus_mdgen": {
            "point": difference_point,
            "ci95": percentile(difference_draws),
        },
        "bootstrap": {
            "draws": BOOTSTRAP_DRAWS,
            "seed": BOOTSTRAP_SEED,
            "protein_resampling": "paired",
            "floor_seed_resampling": "crossed independently within each draw",
        },
    }


def analyze_scope(records: dict[str, dict], scope: str, metrics: list[str]) -> dict:
    if scope == "broad":
        reference = broad_arm(records, "reference_1ns", metrics)
        floors = [broad_arm(records, "iid_1ns", metrics, seed) for seed in FLOOR_SEEDS]
        confrover = broad_arm(records, "confrover", metrics)
        mdgen = broad_arm(records, "mdgen", metrics)
    else:
        reference = deep_arm(records, "reference", metrics)
        floors = [deep_arm(records, "iid", metrics, seed) for seed in FLOOR_SEEDS]
        confrover = deep_arm(records, "confrover", metrics)
        mdgen = deep_arm(records, "mdgen", metrics)
    return summarize(reference, floors, confrover, mdgen)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--root",
        type=Path,
        default=Path(__file__).resolve().parents[1] / "audits" / "pbc_v2",
    )
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()

    root = args.root.resolve()
    output = args.out or root / "metric_family_sensitivity.json"
    broad = load_reports(root, "broad", 36)
    deep = load_reports(root, "deep", 8)

    panels = {"all_temporal_metrics": list(ALL_METRICS)}
    for family, members in FAMILIES.items():
        panels[f"leave_out_{family}"] = [metric for metric in ALL_METRICS if metric not in members]

    results = {}
    for label, metrics in panels.items():
        results[label] = {
            "included_metrics": metrics,
            "broad": analyze_scope(broad, "broad", metrics),
            "deep": analyze_scope(deep, "deep", metrics),
        }

    baseline_direction = np.sign(
        results["all_temporal_metrics"]["broad"]["confrover_minus_mdgen"]["point"]
    )
    result = {
        "schema_version": "lockbox36-pbc-v2-metric-family-sensitivity-v1",
        "status": "PASS",
        "analysis_type": "post hoc family definition for a pre-freeze sensitivity question",
        "frozen_scoring_protocol_changed": False,
        "family_definitions": FAMILIES,
        "rules": [
            "remove complete prespecified families only",
            "do not search metric combinations",
            "recompute temporal majority and reportability after removal",
            "retain native-rollout Layer-4 status",
        ],
        "results": results,
        "summary": {
            "broad_reference_floor_resolved_in_all_panels": all(
                row["broad"]["primary_contract_resolved"] for row in results.values()
            ),
            "deep_reference_floor_resolved_in_all_panels": all(
                row["deep"]["primary_contract_resolved"] for row in results.values()
            ),
            "broad_model_difference_direction_preserved": all(
                np.sign(row["broad"]["confrover_minus_mdgen"]["point"])
                == baseline_direction for row in results.values()
            ),
            "deep_model_difference_direction_preserved": all(
                np.sign(row["deep"]["confrover_minus_mdgen"]["point"])
                == baseline_direction for row in results.values()
            ),
        },
    }
    output.write_text(
        json.dumps(result, indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8",
        newline="\n",
    )
    print(json.dumps(result["summary"], indent=2))
    print(output)


if __name__ == "__main__":
    main()
