#!/usr/bin/env python3
"""Analyze PBC-corrected Lockbox-36 Deep windows after aggregation."""

from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

import numpy as np


REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from dynbench.leaderboard import scorecard
from experiments.lockbox36.analysis.analyze_lockbox_broad_pbc_v2 import (
    BOOTSTRAP_DRAWS,
    BOOTSTRAP_SEED,
    FLOOR_SEEDS,
    common_names,
    crossed_estimand,
    json_safe,
    outcome_map,
    paired_difference,
    reportability,
    sha256,
    temporal_outcome,
    verify_freeze,
)


def load_records(completion_path: Path, expected_schema: str, expected_count: int) -> tuple[dict, dict]:
    completion = json.loads(completion_path.read_text(encoding="utf-8"))
    if (completion.get("schema_version") != expected_schema
            or completion.get("status") != "PASS"
            or completion.get("candidates_verified") != expected_count):
        raise SystemExit(f"invalid completion marker: {completion_path}")
    records = {}
    for row in completion["reports"]:
        path = Path(row["path"])
        if not path.is_file() or path.stat().st_size != row["bytes"] or sha256(path) != row["sha256"]:
            raise SystemExit(f"candidate report failed hash verification: {path}")
        record = json.loads(path.read_text(encoding="utf-8"))
        records[record["candidate_id"]] = record
    if len(records) != expected_count:
        raise SystemExit(f"candidate report coverage mismatch: {len(records)}")
    return completion, records


def aggregate_outcomes(outcomes: list[dict]) -> dict:
    informative = [row for row in outcomes if row["post_gate_pass"] is not None]
    if not informative:
        post_gate = None
        temporal_pass = None
    else:
        post_gate = float(np.mean([row["post_gate_pass"] for row in informative]))
        temporal_pass = float(np.mean([row["temporal_pass_fraction"] for row in informative]))
    counts = [row["n_informative_temporal_metrics"] for row in outcomes]
    return {
        "post_gate_pass": post_gate,
        "temporal_pass_fraction": temporal_pass,
        "n_informative_temporal_metrics": float(np.median(counts)) if counts else 0.0,
        "mean_informative_temporal_metrics": float(np.mean(counts)) if counts else 0.0,
        "windows_total": len(outcomes),
        "windows_informative": len(informative),
        "l4_valid": bool(outcomes[0]["l4_valid"]) if outcomes else False,
    }


def window_arm(records: dict[str, dict], arm: str, floor_seed: int | None = None) -> dict[str, dict]:
    out = {}
    for candidate, record in records.items():
        outcomes = []
        for window in record["windows"]:
            report = window["iid"][floor_seed] if arm == "iid" else window[arm]
            outcomes.append(temporal_outcome(report))
        out[candidate] = aggregate_outcomes(outcomes)
    return out


def subset_outcomes(values: dict[str, dict], names: set[str]) -> dict[str, dict]:
    return {name: row for name, row in values.items() if name in names}


def native_scorecard(records: dict[str, dict], arm: str) -> dict:
    # L2 and L4 are computed on the complete native rollout and are identical across windows.
    reports = [record["windows"][0][arm] for _, record in sorted(records.items())]
    card = scorecard(reports)
    return {
        "n_proteins": len(reports),
        "L2": card["L2"],
        "L4": card["L4"],
        "note": "Temporal fields are omitted here because Deep temporal outcomes are aggregated within protein across ten windows.",
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--completion", type=Path, required=True)
    parser.add_argument("--broad-completion", type=Path, required=True)
    parser.add_argument("--freeze", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    verify_freeze(args.freeze)
    completion, records = load_records(
        args.completion, "lockbox36-deep-scoring-completion-pbc-v2", 8
    )
    _, broad_records = load_records(
        args.broad_completion, "lockbox36-broad-scoring-completion-pbc-v2", 36
    )

    reference = window_arm(records, "reference")
    confrover = window_arm(records, "confrover")
    mdgen = window_arm(records, "mdgen")
    floors = [window_arm(records, "iid", floor_seed=seed) for seed in FLOOR_SEEDS]
    fresh_rng = lambda: np.random.default_rng(BOOTSTRAP_SEED)

    reportability_1ns = reportability(reference, floors, fresh_rng())
    conf_estimand = crossed_estimand(reference, confrover, floors, fresh_rng())
    mdgen_estimand = crossed_estimand(reference, mdgen, floors, fresh_rng())
    model_difference = paired_difference(confrover, mdgen, fresh_rng())

    reference_10ns = {
        candidate: temporal_outcome(record["biokinema_10ns"]["reference"])
        for candidate, record in records.items()
    }
    floors_10ns = [
        {candidate: temporal_outcome(record["biokinema_10ns"]["iid"][seed])
         for candidate, record in records.items()}
        for seed in FLOOR_SEEDS
    ]
    biokinema_samples = []
    for sample in range(5):
        biokinema_samples.append({
            candidate: temporal_outcome(record["biokinema_10ns"]["samples"][sample])
            for candidate, record in records.items()
            if record["biokinema_10ns"]["samples"]
        })
    reportability_10ns = reportability(reference_10ns, floors_10ns, fresh_rng())
    biokinema_estimands = [
        crossed_estimand(reference_10ns, sample, floors_10ns, fresh_rng())
        for sample in biokinema_samples
    ]

    deep_names = set(records)
    broad_reference = subset_outcomes(outcome_map(broad_records, "reference_1ns"), deep_names)
    broad_confrover = subset_outcomes(outcome_map(broad_records, "confrover"), deep_names)
    broad_mdgen = subset_outcomes(outcome_map(broad_records, "mdgen"), deep_names)
    cross_arm = {
        "reference_deep_minus_broad": paired_difference(reference, broad_reference, fresh_rng()),
        "confrover_deep_minus_broad": paired_difference(confrover, broad_confrover, fresh_rng()),
        "mdgen_deep_minus_broad": paired_difference(mdgen, broad_mdgen, fresh_rng()),
    }

    result = {
        "schema_version": "lockbox36-deep-analysis-pbc-v2",
        "status": "PASS",
        "analysis_frozen_before_scores": True,
        "bootstrap": {
            "unit": "protein",
            "draws": BOOTSTRAP_DRAWS,
            "seed": BOOTSTRAP_SEED,
            "window_aggregation": "mean within protein before bootstrap",
            "floor_seed_dimension": "crossed_resampling_to_20",
        },
        "source_completion_sha256": sha256(args.completion),
        "source_broad_completion_sha256": sha256(args.broad_completion),
        "scoring_freeze_sha256": sha256(args.freeze),
        "analysis_script_sha256": sha256(Path(__file__).resolve()),
        "reference_design": "standard floor-coupled three-replicate sensitivity; no fully fit-decoupled fourth replicate was generated",
        "reportability": {
            "1ns_deep_windows": reportability_1ns,
            "10ns_biokinema_secondary": reportability_10ns,
        },
        "deep_1ns": {
            "confrover": conf_estimand,
            "mdgen": mdgen_estimand,
            "paired_confrover_minus_mdgen": model_difference,
            "native_rollout_scorecards": {
                "confrover": native_scorecard(records, "confrover"),
                "mdgen": native_scorecard(records, "mdgen"),
            },
        },
        "broad_to_deep_paired_sensitivity": cross_arm,
        "biokinema_10ns_secondary": {
            "coverage": len(biokinema_samples[0]),
            "technical_failure_ids": sorted(set(records) - set(biokinema_samples[0])),
            "sample_estimands": biokinema_estimands,
            "interpretation_allowed": reportability_10ns["primary_resolved"],
        },
        "claim_boundary": [
            "Deep is a trajectory-length and reference-support sensitivity, not a second leaderboard.",
            "The same model rollout is evaluated against ten reference windows; windows are never treated as independent proteins.",
            "The frozen three-replicate Deep data do not support the older optional fully fit-decoupled four-replicate analysis.",
        ],
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    tmp = args.out.with_suffix(args.out.suffix + ".tmp")
    tmp.write_text(json.dumps(json_safe(result), indent=2, allow_nan=False) + "\n",
                   encoding="utf-8", newline="\n")
    os.replace(tmp, args.out)
    print(f"LOCKBOX36_DEEP_ANALYSIS_COMPLETE {args.out}")


if __name__ == "__main__":
    main()
