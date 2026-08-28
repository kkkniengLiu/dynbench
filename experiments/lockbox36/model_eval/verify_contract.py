#!/usr/bin/env python3
"""Fail-closed verification of the frozen Lockbox model contract."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path


HEX64 = set("0123456789abcdef")


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def require_hash(value: object, label: str) -> None:
    if not isinstance(value, str) or len(value) != 64 or set(value) - HEX64:
        raise ValueError(f"{label} is not a lowercase SHA-256 digest")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--contract", type=Path, required=True)
    parser.add_argument("--freeze-marker", type=Path, required=True)
    parser.add_argument("--root", type=Path, required=True)
    args = parser.parse_args()

    contract = json.loads(args.contract.read_text(encoding="utf-8"))
    marker = json.loads(args.freeze_marker.read_text(encoding="utf-8"))
    if marker.get("schema_version") != "lockbox36-model-eval-freeze-v1":
        raise SystemExit("unsupported model-evaluation freeze marker")
    if marker.get("model_outputs_consulted") is not False or marker.get("reference_outcomes_consulted") is not False:
        raise SystemExit("freeze marker does not certify blind construction")
    if marker.get("model_contract_sha256") != sha256(args.contract):
        raise SystemExit("model contract differs from its freeze marker")
    if contract.get("schema_version") != "lockbox36-model-contract-v1":
        raise SystemExit("unsupported contract schema")
    if contract.get("status") != "frozen":
        raise SystemExit("model contract is not frozen")
    if contract.get("blockers"):
        raise SystemExit("model contract contains unresolved blockers")
    if contract.get("scientific_results_consulted") is not False:
        raise SystemExit("contract does not certify blindness to scientific results")

    files = contract["frozen_files"]
    for label, entry in files.items():
        path = args.root / entry["path"]
        require_hash(entry["sha256"], f"frozen_files.{label}.sha256")
        if not path.is_file() or sha256(path) != entry["sha256"]:
            raise SystemExit(f"frozen file mismatch: {label}")

    inputs_path = args.root / files["input_manifest"]["path"]
    inputs = json.loads(inputs_path.read_text(encoding="utf-8"))
    if inputs["selection_count"] != 36 or inputs["deep_count"] != 8:
        raise SystemExit("input manifest must contain 36 proteins and 8 deep proteins")
    if marker.get("input_manifest_sha256") != sha256(inputs_path):
        raise SystemExit("input manifest differs from its freeze marker")
    analysis_path = args.root / files["analysis_contract"]["path"]
    if marker.get("analysis_contract_sha256") != sha256(analysis_path):
        raise SystemExit("analysis contract differs from its freeze marker")
    ids = [item["candidate_id"] for item in inputs["items"]]
    if len(ids) != len(set(ids)):
        raise SystemExit("duplicate candidate identifier in input manifest")
    if contract["technical_preflight_candidate"] not in ids:
        raise SystemExit("technical preflight candidate is outside the frozen set")
    preflight_candidates = contract.get("technical_preflight_candidates", {})
    if set(preflight_candidates) != {"confrover", "mdgen", "biokinema", "bioemu"}:
        raise SystemExit("technical preflight candidate map is incomplete")
    if any(candidate not in ids for candidate in preflight_candidates.values()):
        raise SystemExit("model-specific technical preflight candidate is outside the frozen set")
    biokinema_selection = json.loads(
        (args.root / files["biokinema_preflight_selection"]["path"]).read_text(encoding="utf-8")
    )
    if (
        biokinema_selection.get("scientific_metrics_computed") is not False
        or biokinema_selection.get("selected_candidate") != preflight_candidates["biokinema"]
    ):
        raise SystemExit("BioKinema technical preflight selection differs from the frozen candidate map")

    with (args.root / files["deep_queue"]["path"]).open(encoding="utf-8", newline="") as handle:
        deep_rows = list(csv.DictReader(handle, delimiter="\t"))
    deep_ids = {row["candidate_id"] for row in deep_rows}
    manifest_deep = {item["candidate_id"] for item in inputs["items"] if item["deep_subset"]}
    if deep_ids != manifest_deep or len(deep_rows) != 24:
        raise SystemExit("deep queue is inconsistent with the frozen input manifest")

    expected_models = {"confrover", "mdgen", "biokinema", "bioemu"}
    models = contract["models"]
    if set(models) != expected_models:
        raise SystemExit("model panel differs from the frozen four-model panel")
    for name, model in models.items():
        require_hash(model["environment"]["conda_explicit_sha256"], f"{name}.conda")
        require_hash(model["environment"]["pip_freeze_sha256"], f"{name}.pip")
        for label, digest in model["assets"].items():
            if label.endswith("sha256"):
                require_hash(digest, f"{name}.{label}")
        if model["coverage_policy"] != "all_36_technical_failures_retained":
            raise SystemExit(f"{name}: coverage policy is not frozen")

    if models["bioemu"]["task"] != "unordered_ensemble" or models["bioemu"]["temporal_endpoint"] != "NA_by_task":
        raise SystemExit("BioEmu applicability contract changed")
    if models["confrover"]["effective_frame_dt_ns"] != 1.0:
        raise SystemExit("ConfRover time contract changed")
    if models["mdgen"]["native_frame_dt_ns"] != 0.05 or models["mdgen"]["score_stride"] != 20:
        raise SystemExit("MDGen time contract changed")
    if models["biokinema"]["native_frame_dt_ns"] != 10.0:
        raise SystemExit("BioKinema time contract changed")

    if contract["failure_policy"]["outcome_dependent_parameter_changes"] != "forbidden":
        raise SystemExit("failure policy permits outcome-dependent tuning")
    print("CONTRACT VERIFIED")


if __name__ == "__main__":
    main()
