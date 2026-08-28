#!/usr/bin/env python3
"""Independently verify PBC-v2 result hashes and primary point estimates."""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np


REPO_ROOT = Path(__file__).resolve().parents[3]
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


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def load_reports(path: Path, schema: str, count: int) -> tuple[dict, dict[str, dict]]:
    completion = json.loads(path.read_text(encoding="utf-8"))
    if (
        completion.get("schema_version") != schema
        or completion.get("status") != "PASS"
        or completion.get("candidates_verified") != count
    ):
        raise ValueError(f"invalid completion marker: {path}")
    reports = {}
    for row in completion["reports"]:
        report_path = Path(row["path"])
        if (
            not report_path.is_file()
            or report_path.stat().st_size != row["bytes"]
            or sha256(report_path) != row["sha256"]
        ):
            raise ValueError(f"report hash mismatch: {report_path}")
        report = json.loads(report_path.read_text(encoding="utf-8"))
        candidate = report["candidate_id"]
        if candidate in reports:
            raise ValueError(f"duplicate report: {candidate}")
        reports[candidate] = report
    if len(reports) != count:
        raise ValueError(f"report coverage mismatch: {len(reports)} != {count}")
    return completion, reports


def outcome(report: dict) -> dict:
    verdicts = [
        report.get("metrics", {}).get(metric, {}).get("verdict")
        for metric in TEMPORAL_METRICS
    ]
    informative = [value for value in verdicts if value not in NON_INFORMATIVE]
    valid = report.get("l4_validity", {}).get("status") == "VALID"
    if not informative:
        post_gate = None
        temporal_fraction = None
    else:
        temporal_fraction = sum(value == "MODEL-OK" for value in informative) / len(informative)
        post_gate = int(temporal_fraction >= 0.5 and valid)
    return {
        "post_gate": post_gate,
        "temporal_fraction": temporal_fraction,
        "support": len(informative),
        "valid": valid,
    }


def broad_arm(records: dict[str, dict], arm: str, sample: int | None = None) -> dict:
    result = {}
    for candidate, record in records.items():
        value = record["reports"][arm]
        if arm == "biokinema_samples":
            if sample is None or sample >= len(value):
                continue
            value = value[sample]
        result[candidate] = outcome(value)
    return result


def deep_arm(records: dict[str, dict], arm: str, seed: int | None = None) -> dict:
    result = {}
    for candidate, record in records.items():
        windows = []
        for window in record["windows"]:
            report = window["iid"][seed] if arm == "iid" else window[arm]
            windows.append(outcome(report))
        informative = [row for row in windows if row["post_gate"] is not None]
        result[candidate] = {
            "post_gate": (
                float(np.mean([row["post_gate"] for row in informative]))
                if informative
                else None
            ),
            "support": float(np.median([row["support"] for row in windows])),
            "valid": bool(windows[0]["valid"]),
        }
    return result


def common(*arms: dict) -> list[str]:
    names = set.intersection(*(set(arm) for arm in arms))
    return sorted(
        name
        for name in names
        if all(arm[name]["post_gate"] is not None for arm in arms)
    )


def mean(arm: dict, names: list[str]) -> float:
    return float(np.mean([arm[name]["post_gate"] for name in names]))


def crossed(reference: dict, model: dict, floors: list[dict]) -> dict:
    names = common(reference, model, *floors)
    ref = mean(reference, names)
    mdl = mean(model, names)
    floor = float(np.mean([[row[name]["post_gate"] for name in names] for row in floors]))
    return {
        "n": len(names),
        "reference": ref,
        "model": mdl,
        "floor": floor,
        "attainment": (mdl - floor) / (ref - floor),
    }


def assert_close(label: str, actual: float, expected: float, tol: float = 1e-12) -> None:
    if not np.isclose(actual, expected, rtol=0.0, atol=tol):
        raise ValueError(f"{label}: {actual} != {expected}")


def verify_freeze(path: Path) -> None:
    freeze = json.loads(path.read_text(encoding="utf-8"))
    if (
        freeze.get("schema_version") != "lockbox36-scoring-freeze-pbc-v2"
        or freeze.get("status") != "frozen_before_scientific_scores"
        or freeze.get("scientific_results_consulted") is not False
    ):
        raise ValueError("invalid PBC-v2 freeze")
    for relative, expected in freeze["files"].items():
        source = REPO_ROOT / relative
        if not source.is_file() or sha256(source) != expected:
            raise ValueError(f"freeze mismatch: {relative}")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--broad-completion", type=Path, required=True)
    parser.add_argument("--deep-completion", type=Path, required=True)
    parser.add_argument("--broad-analysis", type=Path, required=True)
    parser.add_argument("--deep-analysis", type=Path, required=True)
    parser.add_argument("--freeze", type=Path, required=True)
    parser.add_argument("--inputs", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    verify_freeze(args.freeze)
    broad_completion, broad_records = load_reports(
        args.broad_completion, "lockbox36-broad-scoring-completion-pbc-v2", 36
    )
    deep_completion, deep_records = load_reports(
        args.deep_completion, "lockbox36-deep-scoring-completion-pbc-v2", 8
    )
    marker_path = args.inputs / "scoring_inputs.complete.json"
    marker = json.loads(marker_path.read_text(encoding="utf-8"))
    if (
        marker.get("schema_version") != "lockbox36-scoring-inputs-pbc-v2"
        or marker.get("reference_preprocessing") != "triclinic_minimum_image_ca_chain"
        or marker.get("status") != "PASS"
    ):
        raise ValueError("invalid PBC-v2 input marker")
    for completion in (broad_completion, deep_completion):
        if completion["scoring_inputs_sha256"] != sha256(marker_path):
            raise ValueError("completion does not bind the PBC-v2 inputs")
        if completion["scoring_freeze_sha256"] != sha256(args.freeze):
            raise ValueError("completion does not bind the PBC-v2 freeze")

    broad_analysis = json.loads(args.broad_analysis.read_text(encoding="utf-8"))
    deep_analysis = json.loads(args.deep_analysis.read_text(encoding="utf-8"))
    if broad_analysis.get("schema_version") != "lockbox36-broad-analysis-pbc-v2":
        raise ValueError("invalid Broad analysis schema")
    if deep_analysis.get("schema_version") != "lockbox36-deep-analysis-pbc-v2":
        raise ValueError("invalid Deep analysis schema")

    broad_reference = broad_arm(broad_records, "reference_1ns")
    broad_floors = [
        {
            candidate: outcome(record["reports"]["iid_1ns"][seed])
            for candidate, record in broad_records.items()
        }
        for seed in range(20)
    ]
    broad_conf = broad_arm(broad_records, "confrover")
    broad_mdgen = broad_arm(broad_records, "mdgen")
    broad_conf_est = crossed(broad_reference, broad_conf, broad_floors)
    broad_mdgen_est = crossed(broad_reference, broad_mdgen, broad_floors)
    broad_names = common(broad_conf, broad_mdgen)
    broad_difference = mean(broad_conf, broad_names) - mean(broad_mdgen, broad_names)

    deep_reference = deep_arm(deep_records, "reference")
    deep_floors = [deep_arm(deep_records, "iid", seed=seed) for seed in range(20)]
    deep_conf = deep_arm(deep_records, "confrover")
    deep_mdgen = deep_arm(deep_records, "mdgen")
    deep_conf_est = crossed(deep_reference, deep_conf, deep_floors)
    deep_mdgen_est = crossed(deep_reference, deep_mdgen, deep_floors)
    deep_names = common(deep_conf, deep_mdgen)
    deep_difference = mean(deep_conf, deep_names) - mean(deep_mdgen, deep_names)

    expected_broad = broad_analysis["primary_1ns"]
    expected_deep = deep_analysis["deep_1ns"]
    for name, independent, expected in (
        ("broad_confrover", broad_conf_est, expected_broad["confrover"]),
        ("broad_mdgen", broad_mdgen_est, expected_broad["mdgen"]),
        ("deep_confrover", deep_conf_est, expected_deep["confrover"]),
        ("deep_mdgen", deep_mdgen_est, expected_deep["mdgen"]),
    ):
        assert_close(name + "_reference", independent["reference"], expected["reference_pass"])
        assert_close(name + "_model", independent["model"], expected["model_pass"])
        assert_close(name + "_floor", independent["floor"], expected["floor_pass"])
        assert_close(
            name + "_attainment",
            independent["attainment"],
            expected["anchor_gap_attainment"]["point"],
        )
    assert_close(
        "broad_paired_difference",
        broad_difference,
        expected_broad["paired_confrover_minus_mdgen"]["point"],
    )
    assert_close(
        "deep_paired_difference",
        deep_difference,
        expected_deep["paired_confrover_minus_mdgen"]["point"],
    )

    for record in deep_records.values():
        if len(record["windows"]) != 10:
            raise ValueError("Deep report does not contain ten windows")
        if any(len(window["iid"]) != 20 for window in record["windows"]):
            raise ValueError("Deep report does not contain 20 floor seeds per window")

    result = {
        "schema_version": "lockbox36-pbc-v2-independent-result-verification",
        "status": "PASS",
        "analysis_modules_imported": False,
        "hashes": {
            "broad_completion": sha256(args.broad_completion),
            "deep_completion": sha256(args.deep_completion),
            "broad_analysis": sha256(args.broad_analysis),
            "deep_analysis": sha256(args.deep_analysis),
            "scoring_inputs": sha256(marker_path),
            "scoring_freeze": sha256(args.freeze),
        },
        "broad": {
            "confrover": broad_conf_est,
            "mdgen": broad_mdgen_est,
            "paired_confrover_minus_mdgen": broad_difference,
        },
        "deep": {
            "confrover": deep_conf_est,
            "mdgen": deep_mdgen_est,
            "paired_confrover_minus_mdgen": deep_difference,
        },
        "coverage": {
            "broad": len(broad_records),
            "deep": len(deep_records),
            "broad_biokinema_verified": broad_completion["biokinema_valid_coverage"],
            "deep_biokinema_verified": deep_completion["biokinema_valid_coverage"],
        },
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(
        json.dumps(result, indent=2) + "\n", encoding="utf-8", newline="\n"
    )
    print(f"PBC_V2_INDEPENDENT_RESULT_VERIFICATION_PASS {args.out}")


if __name__ == "__main__":
    main()
