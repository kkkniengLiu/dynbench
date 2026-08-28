#!/usr/bin/env python3
"""Decompose PBC-v2 ordered-model outcomes into temporal and L4 mechanisms."""

from __future__ import annotations

import argparse
import hashlib
import json
from collections import Counter
from pathlib import Path


TEMPORAL_METRICS = (
    "timescale_logcorr",
    "timescale_logw1",
    "tacf_w1",
    "vamp2_reldiff",
    "dir_predict_r2_absdiff",
    "transition_matrix_l1",
    "mfpt_logw1",
)
NON_INFORMATIVE = {None, "NA", "SATURATED"}
PASS = {"MODEL-OK"}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def load_completion(path: Path, expected_schema: str) -> tuple[dict, dict[str, dict]]:
    completion = json.loads(path.read_text(encoding="utf-8"))
    if completion.get("schema_version") != expected_schema or completion.get("status") != "PASS":
        raise ValueError(f"invalid completion marker: {path}")
    reports = {}
    for item in completion["reports"]:
        report_path = Path(item["path"])
        if report_path.stat().st_size != item["bytes"] or sha256(report_path) != item["sha256"]:
            raise ValueError(f"report inventory mismatch: {report_path}")
        reports[item["candidate_id"]] = json.loads(report_path.read_text(encoding="utf-8"))
    if len(reports) != completion["candidates_verified"]:
        raise ValueError("candidate coverage mismatch")
    return completion, reports


def outcome(report: dict) -> dict:
    verdicts = [
        report.get("metrics", {}).get(metric, {}).get("verdict")
        for metric in TEMPORAL_METRICS
    ]
    informative = [verdict for verdict in verdicts if verdict not in NON_INFORMATIVE]
    temporal_fraction = (
        sum(verdict in PASS for verdict in informative) / len(informative)
        if informative
        else None
    )
    temporal_pass = temporal_fraction is not None and temporal_fraction >= 0.5
    l4_valid = report.get("l4_validity", {}).get("status") == "VALID"
    if temporal_fraction is None:
        category = "unresolved_temporal_support"
    elif temporal_pass and l4_valid:
        category = "post_gate_pass"
    elif temporal_pass:
        category = "temporal_pass_l4_blocked"
    elif l4_valid:
        category = "l4_valid_temporal_fail"
    else:
        category = "temporal_and_l4_fail"
    return {
        "category": category,
        "temporal_pass": temporal_pass if temporal_fraction is not None else None,
        "temporal_pass_fraction": temporal_fraction,
        "n_informative_temporal_metrics": len(informative),
        "l4_valid": l4_valid,
    }


def broad_summary(records: dict[str, dict], model: str) -> dict:
    rows = {candidate: outcome(record["reports"][model]) for candidate, record in records.items()}
    counts = Counter(row["category"] for row in rows.values())
    return {
        "n_proteins": len(rows),
        "category_counts": dict(sorted(counts.items())),
        "temporal_majority_pass_fraction": sum(row["temporal_pass"] is True for row in rows.values()) / len(rows),
        "l4_valid_fraction": sum(row["l4_valid"] for row in rows.values()) / len(rows),
        "post_gate_pass_fraction": sum(row["category"] == "post_gate_pass" for row in rows.values()) / len(rows),
        "per_protein": rows,
    }


def deep_summary(records: dict[str, dict], model: str) -> dict:
    protein_rows = {}
    all_windows = []
    for candidate, record in records.items():
        windows = [outcome(window[model]) for window in record["windows"]]
        if len(windows) != 10:
            raise ValueError(f"{candidate}/{model}: expected ten windows")
        all_windows.extend(windows)
        protein_rows[candidate] = {
            "window_category_counts": dict(sorted(Counter(row["category"] for row in windows).items())),
            "mean_temporal_majority_pass": sum(row["temporal_pass"] is True for row in windows) / 10,
            "mean_post_gate_pass": sum(row["category"] == "post_gate_pass" for row in windows) / 10,
            "native_rollout_l4_valid": windows[0]["l4_valid"],
        }
        if len({row["l4_valid"] for row in windows}) != 1:
            raise ValueError(f"{candidate}/{model}: native-rollout L4 changed across windows")
    counts = Counter(row["category"] for row in all_windows)
    return {
        "n_proteins": len(protein_rows),
        "n_windows": len(all_windows),
        "window_category_counts": dict(sorted(counts.items())),
        "mean_temporal_majority_pass": sum(row["temporal_pass"] is True for row in all_windows) / len(all_windows),
        "native_rollout_l4_valid_fraction": sum(row["native_rollout_l4_valid"] for row in protein_rows.values()) / len(protein_rows),
        "mean_post_gate_pass": sum(row["category"] == "post_gate_pass" for row in all_windows) / len(all_windows),
        "per_protein": protein_rows,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--broad-completion", type=Path, required=True)
    parser.add_argument("--deep-completion", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    broad_completion, broad_records = load_completion(
        args.broad_completion, "lockbox36-broad-scoring-completion-pbc-v2"
    )
    deep_completion, deep_records = load_completion(
        args.deep_completion, "lockbox36-deep-scoring-completion-pbc-v2"
    )
    result = {
        "schema_version": "lockbox36-pbc-v2-failure-mode-audit",
        "status": "PASS",
        "purpose": "post-result mechanism decomposition; no score or threshold was changed",
        "source_hashes": {
            "broad_completion": sha256(args.broad_completion),
            "deep_completion": sha256(args.deep_completion),
            "broad_scoring_freeze": broad_completion["scoring_freeze_sha256"],
            "deep_scoring_freeze": deep_completion["scoring_freeze_sha256"],
        },
        "broad": {
            model: broad_summary(broad_records, model)
            for model in ("confrover", "mdgen")
        },
        "deep": {
            model: deep_summary(deep_records, model)
            for model in ("confrover", "mdgen")
        },
        "claim_boundary": (
            "This audit attributes observed pass/fail outcomes to temporal-majority and "
            "native-rollout L4 components. It does not establish causal model mechanisms "
            "or general superiority outside Lockbox-36."
        ),
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8", newline="\n")
    print(f"PBC_V2_FAILURE_MODE_AUDIT_PASS {args.out}")


if __name__ == "__main__":
    main()
