"""Add one ordered model to a completed future-contact downstream result."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

from .downstream_future_contacts import (
    ContactSpec,
    _json_value,
    _load_submission,
    atlas_reference,
    bootstrap_mean,
    choose_model_lag,
    contact_states,
    fit_contact_operator,
    operator_brier,
    risk_coverage,
    select_dynamic_pairs,
    selection_scores,
    summarize_policies,
)
from .protocol import evaluate_protein


def load_json(path: str | Path) -> dict:
    with Path(path).open(encoding="utf-8") as handle:
        return json.load(handle)


def extend(cli: argparse.Namespace) -> dict:
    base = load_json(cli.base_result)
    if "candidate_rows" not in base:
        raise ValueError("base result has no candidate rows")
    submission = Path(cli.submission)
    if not submission.is_dir():
        raise FileNotFoundError(submission)

    params = base["frozen_parameters"]
    if cli.model in params["models"]:
        raise ValueError(f"{cli.model} is already in the base result")
    spec = ContactSpec(**params["contact_spec"])
    model_lags = [
        int(value) for value in str(params["model_lag_candidates"]).split(",")
        if str(value).strip()
    ]
    bootstrap = int(params["bootstrap_resamples"])
    seed = int(params["seed"])

    available = {path.stem for path in submission.glob("*.npz")}
    common = sorted(set(base["protein_controls"]) & available)
    if not common:
        raise RuntimeError("no common proteins for expansion model")

    controls = {
        key: base["protein_controls"][key]
        for key in common
    }
    rows = [
        row for row in base["candidate_rows"]
        if row["protein"] in controls
    ]
    new_rows = []
    for index, key in enumerate(common):
        reps, _ = atlas_reference(cli.h5, key, cli.ca_index, None)
        r1, r2, r3 = reps[:3]
        pairs = select_dynamic_pairs(r1, spec)
        if len(pairs) < spec.min_contacts:
            raise RuntimeError(
                f"{key}: base result was eligible but pair selection now failed"
            )
        s2 = contact_states(r2, pairs, spec.threshold)
        s3 = contact_states(r3, pairs, spec.threshold)
        model_ca, ordered = _load_submission(submission / f"{key}.npz")
        if not ordered:
            raise ValueError(f"{key}: expansion submission is not ordered")
        if model_ca.shape[1] != r1.shape[1]:
            raise ValueError(
                f"{key}: L mismatch model={model_ca.shape[1]} ref={r1.shape[1]}"
            )
        sm = contact_states(model_ca, pairs, spec.threshold)
        target_rate = controls[key]["r2_switch_rate"]
        lag, rates = choose_model_lag(sm, target_rate, model_lags)
        report = evaluate_protein(
            cli.model,
            model_ca,
            None,
            replicates=[r1, r2],
            n_modes=cli.n_modes,
            seed=seed,
            ordered=True,
        )
        row = {
            "protein": key,
            "model": cli.model,
            "n_contacts": int(len(pairs)),
            "selected_model_lag": lag,
            "model_switch_rates": rates,
            "brier_calibrated": operator_brier(
                fit_contact_operator(sm, lag), s3, params["reference_lag_frames"]
            ),
            "brier_fixed_lag1": operator_brier(
                fit_contact_operator(sm, 1), s3, params["reference_lag_frames"]
            ),
            "scores": selection_scores(report),
            "l4_status_r1_r2": report["l4_validity"]["status"],
            "screened": controls[key].get("screened"),
        }
        rows.append(row)
        new_rows.append(row)
        print(f"expand {index + 1}/{len(common)} {key}", flush=True)

    policy_summary, paired, _ = summarize_policies(
        rows, controls, bootstrap, seed
    )
    model_summary = {}
    model_names = sorted({row["model"] for row in rows})
    for model in model_names:
        model_rows = [row for row in rows if row["model"] == model]
        model_summary[model] = {
            "n": len(model_rows),
            "brier_calibrated": bootstrap_mean(
                [row["brier_calibrated"] for row in model_rows], bootstrap, seed
            ),
            "brier_fixed_lag1": bootstrap_mean(
                [row["brier_fixed_lag1"] for row in model_rows], bootstrap, seed
            ),
            "l4_valid_fraction_r1_r2": (
                sum(row["scores"]["l4_valid"] for row in model_rows)
                / len(model_rows)
            ),
        }

    gate_rows = [
        row for row in base["reference_gate"]["per_protein"]
        if row["protein"] in controls
    ]
    gate = bootstrap_mean(
        [row["difference"] for row in gate_rows], bootstrap, seed
    )
    gate_pass = gate["n"] >= 20 and gate["ci95"][1] < 0
    primary = paired["dynbench_minus_l2"]
    coverage = policy_summary["dynbench"]["coverage_fraction"]
    go = (
        gate_pass
        and primary["n"] >= 20
        and coverage >= 0.25
        and primary["ci95"][1] < 0
    )

    output = dict(base)
    output.update({
        "schema_version": "downstream-future-contacts-expansion-v1",
        "status": "GO_DOWNSTREAM_CLOSURE" if go else "NULL_DOWNSTREAM_SELECTION",
        "frozen_parameters": {
            **params,
            "models": model_names,
        },
        "reference_gate": {
            "pass": gate_pass,
            "paired_dynamic_minus_iid": gate,
            "per_protein": gate_rows,
        },
        "protein_controls": controls,
        "candidate_rows": rows,
        "model_summary": model_summary,
        "policy_summary": policy_summary,
        "paired_policy_differences": paired,
        "risk_coverage": risk_coverage(rows),
        "decision": {
            "go": go,
            "requirements": {
                "reference_gate_passed": gate_pass,
                "dynbench_coverage_at_least_0.25": coverage >= 0.25,
                "at_least_20_paired_proteins": primary["n"] >= 20,
                "primary_upper_ci_below_zero": primary["ci95"][1] < 0,
            },
        },
        "expansion": {
            "base_result": str(cli.base_result),
            "added_model": cli.model,
            "common_proteins": len(common),
            "new_candidate_rows": len(new_rows),
            "analysis_status": "labelled expansion; original result retained",
        },
    })
    return output


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--base-result", required=True)
    parser.add_argument("--model", required=True)
    parser.add_argument("--submission", required=True)
    parser.add_argument("--h5", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--ca-index", type=int, default=1)
    parser.add_argument("--n-modes", type=int, default=10)
    args = parser.parse_args()
    result = extend(args)
    Path(args.out).write_text(
        json.dumps(result, indent=2, default=_json_value), encoding="utf-8"
    )
    print(f"{result['status']} -> {args.out}")


if __name__ == "__main__":
    main()
