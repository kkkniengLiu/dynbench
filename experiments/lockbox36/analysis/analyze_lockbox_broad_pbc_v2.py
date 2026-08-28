#!/usr/bin/env python3
"""Analyze the PBC-corrected Lockbox-36 Broad score matrix."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
from pathlib import Path

import numpy as np


REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from dynbench.bootstrap_ci import bootstrap_model_ci
from dynbench.leaderboard import _PASS, _layer_metrics, scorecard
from dynbench.metrics import TEMPORAL_METRICS


BOOTSTRAP_DRAWS = 2000
BOOTSTRAP_SEED = 0
FLOOR_SEEDS = list(range(20))
TEMPORAL_L3 = [m for m in _layer_metrics("L3") if m in TEMPORAL_METRICS]
NON_INFORMATIVE = {None, "NA", "SATURATED"}
GAP_THRESHOLDS = [0.20, 0.25, 0.30, 0.35, 0.40]
SUPPORT_THRESHOLDS = [2, 3, 4]


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def verify_freeze(path: Path) -> dict:
    freeze = json.loads(path.read_text(encoding="utf-8"))
    if (freeze.get("status") != "frozen_before_scientific_scores"
            or freeze.get("scientific_results_consulted") is not False):
        raise SystemExit("scoring freeze is not in its pre-result state")
    for relative, expected in freeze["files"].items():
        source = REPO_ROOT / relative
        if not source.is_file() or sha256(source) != expected:
            raise SystemExit(f"scoring freeze hash mismatch: {relative}")
    return freeze


def finite(value) -> float | None:
    value = float(value)
    return value if np.isfinite(value) else None


def json_safe(value):
    if isinstance(value, dict):
        return {str(key): json_safe(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [json_safe(item) for item in value]
    if isinstance(value, np.generic):
        value = value.item()
    if isinstance(value, float) and not np.isfinite(value):
        return None
    return value


def percentile(values: list[float]) -> list[float | None]:
    valid = np.asarray([x for x in values if np.isfinite(x)], dtype=float)
    if not len(valid):
        return [None, None]
    return [float(np.percentile(valid, 2.5)), float(np.percentile(valid, 97.5))]


def temporal_outcome(report: dict) -> dict:
    verdicts = {
        metric: report.get("metrics", {}).get(metric, {}).get("verdict")
        for metric in TEMPORAL_L3
    }
    informative = [value for value in verdicts.values() if value not in NON_INFORMATIVE]
    valid = report.get("l4_validity", {}).get("status") == "VALID"
    if not informative:
        post_gate = None
        temporal_pass = None
    else:
        temporal_pass = sum(value in _PASS for value in informative) / len(informative)
        post_gate = int(temporal_pass >= 0.5 and valid)
    return {
        "post_gate_pass": post_gate,
        "temporal_pass_fraction": finite(temporal_pass) if temporal_pass is not None else None,
        "n_informative_temporal_metrics": len(informative),
        "l4_valid": valid,
        "verdicts": verdicts,
    }


def outcome_map(records: dict[str, dict], key: str, sample: int | None = None) -> dict[str, dict]:
    out = {}
    for candidate, record in records.items():
        if key == "biokinema_samples":
            reports = record["reports"][key]
            if sample is None or sample >= len(reports):
                continue
            report = reports[sample]
        else:
            report = record["reports"][key]
        out[candidate] = temporal_outcome(report)
    return out


def indicator_values(outcomes: dict[str, dict], names: list[str]) -> np.ndarray:
    return np.asarray([outcomes[name]["post_gate_pass"] for name in names], dtype=float)


def common_names(*outcome_sets: dict[str, dict]) -> list[str]:
    names = set.intersection(*(set(values) for values in outcome_sets))
    return sorted(
        name for name in names
        if all(values[name]["post_gate_pass"] is not None for values in outcome_sets)
    )


def crossed_estimand(reference: dict[str, dict], model: dict[str, dict],
                     floors: list[dict[str, dict]], rng: np.random.Generator) -> dict:
    names = common_names(reference, model, *floors)
    if not names:
        raise ValueError("no common informative proteins for crossed estimand")
    reference_values = indicator_values(reference, names)
    model_values = indicator_values(model, names)
    floor_values = np.asarray([indicator_values(floor, names) for floor in floors])
    n_proteins = len(names)
    n_seeds = len(floors)

    reference_point = float(reference_values.mean())
    model_point = float(model_values.mean())
    floor_point = float(floor_values.mean())
    denominator = reference_point - floor_point
    attainment = ((model_point - floor_point) / denominator
                   if denominator > 0 else float("nan"))

    boot = {key: [] for key in (
        "reference_minus_floor", "model_minus_floor", "reference_minus_model",
        "attainment",
    )}
    bad_denominator = 0
    for _ in range(BOOTSTRAP_DRAWS):
        protein_idx = rng.integers(0, n_proteins, n_proteins)
        seed_idx = rng.integers(0, n_seeds, n_seeds)
        ref_b = float(reference_values[protein_idx].mean())
        model_b = float(model_values[protein_idx].mean())
        floor_b = float(floor_values[np.ix_(seed_idx, protein_idx)].mean())
        gap_b = ref_b - floor_b
        boot["reference_minus_floor"].append(gap_b)
        boot["model_minus_floor"].append(model_b - floor_b)
        boot["reference_minus_model"].append(ref_b - model_b)
        if gap_b > 0:
            boot["attainment"].append((model_b - floor_b) / gap_b)
        else:
            boot["attainment"].append(float("nan"))
            bad_denominator += 1

    def cell(point: float, key: str) -> dict:
        lo, hi = percentile(boot[key])
        return {"point": finite(point), "lo": lo, "hi": hi}

    return {
        "n_proteins": n_proteins,
        "candidate_ids": names,
        "n_floor_seeds": n_seeds,
        "reference_pass": reference_point,
        "model_pass": model_point,
        "floor_pass": floor_point,
        "reference_minus_floor": cell(denominator, "reference_minus_floor"),
        "model_minus_floor": cell(model_point - floor_point, "model_minus_floor"),
        "reference_minus_model": cell(reference_point - model_point, "reference_minus_model"),
        "anchor_gap_attainment": cell(attainment, "attainment"),
        "nonpositive_denominator_draws": bad_denominator,
    }


def paired_difference(left: dict[str, dict], right: dict[str, dict],
                      rng: np.random.Generator) -> dict:
    names = common_names(left, right)
    a = indicator_values(left, names)
    b = indicator_values(right, names)
    point = float(np.mean(a - b))
    boots = []
    for _ in range(BOOTSTRAP_DRAWS):
        idx = rng.integers(0, len(names), len(names))
        boots.append(float(np.mean(a[idx] - b[idx])))
    lo, hi = percentile(boots)
    return {
        "n_proteins": len(names),
        "candidate_ids": names,
        "point": point,
        "lo": lo,
        "hi": hi,
    }


def reportability(reference: dict[str, dict], floors: list[dict[str, dict]],
                  rng: np.random.Generator) -> dict:
    # The model placeholder is the reference itself; only the anchor gap is consumed.
    anchor = crossed_estimand(reference, reference, floors, rng)
    counts = [row["n_informative_temporal_metrics"] for row in reference.values()
              if row["post_gate_pass"] is not None]
    median_support = float(np.median(counts)) if counts else 0.0
    p10_support = float(np.percentile(counts, 10)) if counts else 0.0
    gap = anchor["reference_minus_floor"]
    ci_excludes_zero = gap["lo"] is not None and gap["lo"] > 0
    grid = []
    for gap_threshold in GAP_THRESHOLDS:
        for support_threshold in SUPPORT_THRESHOLDS:
            resolved = bool(
                ci_excludes_zero
                and gap["point"] is not None
                and gap["point"] >= gap_threshold
                and median_support >= support_threshold
            )
            grid.append({
                "minimum_reference_floor_gap": gap_threshold,
                "minimum_median_informative_metrics": support_threshold,
                "resolved": resolved,
            })
    primary_resolved = bool(
        ci_excludes_zero and gap["point"] is not None and gap["point"] >= 0.30
        and median_support >= 3
    )
    return {
        "reference_minus_floor": gap,
        "median_informative_temporal_metrics": median_support,
        "p10_informative_temporal_metrics": p10_support,
        "ci_excludes_zero": ci_excludes_zero,
        "primary_thresholds": {"gap": 0.30, "median_support": 3},
        "primary_resolved": primary_resolved,
        "sensitivity_grid": grid,
        "resolved_cells": sum(row["resolved"] for row in grid),
        "grid_cells": len(grid),
    }


def scorecard_bundle(reports: list[dict]) -> dict:
    return {
        "scorecard": scorecard(reports),
        "protein_bootstrap_95ci": bootstrap_model_ci(
            reports, n_boot=BOOTSTRAP_DRAWS, seed=BOOTSTRAP_SEED
        ),
    }


def load_records(completion_path: Path) -> tuple[dict, dict[str, dict]]:
    completion = json.loads(completion_path.read_text(encoding="utf-8"))
    if (completion.get("schema_version") != "lockbox36-broad-scoring-completion-pbc-v2"
            or completion.get("status") != "PASS"
            or completion.get("candidates_verified") != 36):
        raise SystemExit("Broad scoring completion marker is not valid")
    records = {}
    for row in completion["reports"]:
        path = Path(row["path"])
        if not path.is_file() or path.stat().st_size != row["bytes"] or sha256(path) != row["sha256"]:
            raise SystemExit(f"candidate report failed hash verification: {path}")
        record = json.loads(path.read_text(encoding="utf-8"))
        candidate = record["candidate_id"]
        if candidate in records:
            raise SystemExit(f"duplicate candidate report: {candidate}")
        records[candidate] = record
    if len(records) != 36:
        raise SystemExit("Broad candidate report coverage is not 36")
    return completion, records


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--completion", type=Path, required=True)
    parser.add_argument("--freeze", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    verify_freeze(args.freeze)
    completion, records = load_records(args.completion)
    reference_1ns = outcome_map(records, "reference_1ns")
    floors_1ns = [
        {candidate: temporal_outcome(record["reports"]["iid_1ns"][seed])
         for candidate, record in records.items()}
        for seed in FLOOR_SEEDS
    ]
    confrover = outcome_map(records, "confrover")
    mdgen = outcome_map(records, "mdgen")
    reference_10ns = outcome_map(records, "reference_10ns")
    floors_10ns = [
        {candidate: temporal_outcome(record["reports"]["iid_10ns"][seed])
         for candidate, record in records.items()}
        for seed in FLOOR_SEEDS
    ]
    biokinema_samples = [outcome_map(records, "biokinema_samples", sample=i) for i in range(5)]

    fresh_rng = lambda: np.random.default_rng(BOOTSTRAP_SEED)
    reportability_1ns = reportability(reference_1ns, floors_1ns, fresh_rng())
    reportability_10ns = reportability(reference_10ns, floors_10ns, fresh_rng())
    conf_estimand = crossed_estimand(reference_1ns, confrover, floors_1ns, fresh_rng())
    mdgen_estimand = crossed_estimand(reference_1ns, mdgen, floors_1ns, fresh_rng())
    model_difference = paired_difference(confrover, mdgen, fresh_rng())

    biokinema_estimands = [
        crossed_estimand(reference_10ns, sample, floors_10ns, fresh_rng())
        for sample in biokinema_samples
    ]

    model_reports = {
        "reference_1ns": [records[candidate]["reports"]["reference_1ns"] for candidate in sorted(records)],
        "confrover": [records[candidate]["reports"]["confrover"] for candidate in sorted(records)],
        "mdgen": [records[candidate]["reports"]["mdgen"] for candidate in sorted(records)],
        "bioemu": [records[candidate]["reports"]["bioemu"] for candidate in sorted(records)],
        "reference_10ns": [records[candidate]["reports"]["reference_10ns"] for candidate in sorted(records)],
        "biokinema_sample0": [records[candidate]["reports"]["biokinema_samples"][0]
                               for candidate in sorted(records)
                               if records[candidate]["reports"]["biokinema_samples"]],
    }
    scorecards = {name: scorecard_bundle(reports) for name, reports in model_reports.items()}

    result = {
        "schema_version": "lockbox36-broad-analysis-pbc-v2",
        "status": "PASS",
        "analysis_frozen_before_scores": True,
        "bootstrap": {"unit": "protein", "draws": BOOTSTRAP_DRAWS,
                      "seed": BOOTSTRAP_SEED,
                      "floor_seed_dimension": "crossed_resampling_to_20"},
        "source_completion_sha256": sha256(args.completion),
        "scoring_freeze_sha256": sha256(args.freeze),
        "analysis_script_sha256": sha256(Path(__file__).resolve()),
        "source_core_hashes": completion["core_source_sha256"],
        "reportability": {"1ns_primary": reportability_1ns,
                          "10ns_biokinema_secondary": reportability_10ns},
        "primary_1ns": {
            "confrover": conf_estimand,
            "mdgen": mdgen_estimand,
            "paired_confrover_minus_mdgen": model_difference,
        },
        "biokinema_10ns_secondary": {
            "coverage": len(biokinema_samples[0]),
            "technical_failure_ids": sorted(set(records) - set(biokinema_samples[0])),
            "primary_sample_index": 0,
            "sample_estimands": biokinema_estimands,
            "interpretation_allowed": reportability_10ns["primary_resolved"],
        },
        "bioemu_applicability": {
            "coverage": 36,
            "temporal_endpoint": "NA_by_task",
        },
        "scorecards": scorecards,
        "claim_boundary": [
            "Post-gate pass rates are operational benchmark outcomes, not fractions of physical dynamics learned.",
            "BioKinema is interpreted only if the independently computed 10-ns reportability gate passes.",
            "BioKinema technical failures are missing cells, never zero scores.",
            "BioEmu is unordered and remains NA by task for temporal endpoints.",
        ],
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    tmp = args.out.with_suffix(args.out.suffix + ".tmp")
    tmp.write_text(json.dumps(json_safe(result), indent=2, allow_nan=False) + "\n",
                   encoding="utf-8", newline="\n")
    os.replace(tmp, args.out)
    print(f"LOCKBOX36_BROAD_ANALYSIS_COMPLETE {args.out}")


if __name__ == "__main__":
    main()
