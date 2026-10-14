"""Held-out downstream validation for Dynbench.

The experiment asks whether the benchmark selects ordered trajectories that
better predict future residue contacts in a reference replicate that was not
used for contact discovery, clock calibration, or model selection.

R1: contact discovery and first reference operator.
R2: reference-only gate, model clock calibration, and Dynbench selection scores.
R3: final future-contact Brier score only.

This module is deliberately separate from the frozen leaderboard implementation.
It reads existing submission NPZ files and never changes their reports.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

import numpy as np

from .adapters import atlas_reference
from .leaderboard import _layer_metrics
from .metrics import METRIC_CLASS, TEMPORAL_METRICS
from .protocol import evaluate_protein


PASS = {"MODEL-OK"}


@dataclass(frozen=True)
class ContactSpec:
    threshold: float = 8.0
    min_sequence_separation: int = 4
    min_occupancy: float = 0.02
    max_occupancy: float = 0.98
    min_switches: int = 1
    min_contacts: int = 16
    max_contacts: int = 256


def _pair_candidates(length: int, min_separation: int) -> tuple[np.ndarray, np.ndarray]:
    i, j = np.triu_indices(length, k=min_separation)
    return i.astype(np.int32), j.astype(np.int32)


def contact_states(
    ca: np.ndarray,
    pairs: np.ndarray,
    threshold: float = 8.0,
    chunk_size: int = 4096,
) -> np.ndarray:
    """Return binary contact states with shape (T, K) without allocating T x L x L."""
    ca = np.asarray(ca, dtype=np.float32)
    pairs = np.asarray(pairs, dtype=np.int32)
    if ca.ndim != 3 or ca.shape[-1] != 3:
        raise ValueError(f"ca must be (T,L,3); got {ca.shape}")
    if pairs.ndim != 2 or pairs.shape[1] != 2:
        raise ValueError(f"pairs must be (K,2); got {pairs.shape}")
    out = np.empty((len(ca), len(pairs)), dtype=bool)
    thr2 = float(threshold) ** 2
    for start in range(0, len(pairs), chunk_size):
        p = pairs[start:start + chunk_size]
        delta = ca[:, p[:, 0], :] - ca[:, p[:, 1], :]
        out[:, start:start + len(p)] = np.einsum("tkd,tkd->tk", delta, delta) < thr2
    return out


def select_dynamic_pairs(ca_r1: np.ndarray, spec: ContactSpec) -> np.ndarray:
    """Select dynamic contact pairs using R1 only."""
    i, j = _pair_candidates(ca_r1.shape[1], spec.min_sequence_separation)
    pairs = np.column_stack([i, j])
    states = contact_states(ca_r1, pairs, spec.threshold)
    occ = states.mean(axis=0)
    switches = np.count_nonzero(states[1:] != states[:-1], axis=0)
    keep = (
        (occ >= spec.min_occupancy)
        & (occ <= spec.max_occupancy)
        & (switches >= spec.min_switches)
    )
    pairs = pairs[keep]
    if not len(pairs):
        return pairs
    occ = occ[keep]
    switches = switches[keep]
    # Occupancy near one half and repeated switching both increase information.
    rank_score = 4.0 * occ * (1.0 - occ) * np.log1p(switches)
    order = np.lexsort((pairs[:, 1], pairs[:, 0], -rank_score))
    return pairs[order[:spec.max_contacts]]


def fit_contact_operator(states: np.ndarray, lag: int = 1, alpha: float = 0.5) -> np.ndarray:
    """Fit P(next contact=1 | current state in {0,1}) for every contact."""
    states = np.asarray(states, dtype=bool)
    if lag < 1 or len(states) <= lag:
        raise ValueError(f"lag={lag} invalid for T={len(states)}")
    cur, nxt = states[:-lag], states[lag:]
    probs = np.empty((2, states.shape[1]), dtype=float)
    for state in (0, 1):
        mask = cur == bool(state)
        n = mask.sum(axis=0)
        ones = np.logical_and(mask, nxt).sum(axis=0)
        probs[state] = (ones + alpha) / (n + 2.0 * alpha)
    return probs


def fit_iid_operator(states: np.ndarray, alpha: float = 0.5) -> np.ndarray:
    states = np.asarray(states, dtype=bool)
    p = (states.sum(axis=0) + alpha) / (len(states) + 2.0 * alpha)
    return np.vstack([p, p])


def operator_brier(operator: np.ndarray, target_states: np.ndarray, lag: int = 1) -> float:
    """Equal-contact Brier score: time mean per contact, then contact mean."""
    target_states = np.asarray(target_states, dtype=bool)
    if lag < 1 or len(target_states) <= lag:
        return float("nan")
    cur = target_states[:-lag]
    nxt = target_states[lag:].astype(float)
    pred = np.where(cur, operator[1][None, :], operator[0][None, :])
    return float(np.mean(np.mean((pred - nxt) ** 2, axis=0)))


def persistence_brier(target_states: np.ndarray, lag: int = 1) -> float:
    target_states = np.asarray(target_states, dtype=bool)
    if lag < 1 or len(target_states) <= lag:
        return float("nan")
    return float(np.mean(target_states[:-lag] != target_states[lag:]))


def switch_rate(states: np.ndarray, lag: int = 1) -> float:
    states = np.asarray(states, dtype=bool)
    if lag < 1 or len(states) <= lag:
        return float("nan")
    return float(np.mean(states[:-lag] != states[lag:]))


def choose_model_lag(
    model_states: np.ndarray,
    target_switch_rate: float,
    candidates: Iterable[int],
) -> tuple[int, dict[int, float]]:
    """Generously calibrate one scalar model clock against R2."""
    rates = {}
    for lag in candidates:
        if 0 < lag < len(model_states):
            rates[int(lag)] = switch_rate(model_states, int(lag))
    if not rates:
        raise ValueError("no candidate model lag fits the submitted trajectory")
    eps = 1e-6

    def logit(x: float) -> float:
        x = min(max(float(x), eps), 1.0 - eps)
        return math.log(x / (1.0 - x))

    target = logit(target_switch_rate)
    best = min(rates, key=lambda lag: (abs(logit(rates[lag]) - target), lag))
    return int(best), rates


def informative_pass_fraction(report: dict, metrics: Iterable[str]) -> float:
    verdicts = [
        report.get("metrics", {}).get(m, {}).get("verdict")
        for m in metrics
    ]
    verdicts = [v for v in verdicts if v and v not in ("NA", "SATURATED")]
    if not verdicts:
        return float("nan")
    return float(sum(v in PASS for v in verdicts) / len(verdicts))


def selection_scores(report: dict) -> dict:
    l2 = informative_pass_fraction(report, _layer_metrics("L2"))
    temporal = informative_pass_fraction(
        report,
        [m for m, cls in METRIC_CLASS.items() if cls == "B" and m in TEMPORAL_METRICS],
    )
    valid = report.get("l4_validity", {}).get("status") == "VALID"
    return {
        "l2": l2,
        "l3_temporal": temporal,
        "l4_valid": bool(valid),
        "dynbench": temporal if valid else float("-inf"),
    }


def bootstrap_mean(
    values: Iterable[float],
    n_boot: int = 2000,
    seed: int = 20260725,
) -> dict:
    x = np.asarray(list(values), dtype=float)
    x = x[np.isfinite(x)]
    if not len(x):
        return {"n": 0, "mean": None, "ci95": [None, None]}
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(x), size=(n_boot, len(x)))
    boot = x[idx].mean(axis=1)
    return {
        "n": int(len(x)),
        "mean": float(x.mean()),
        "ci95": [float(np.quantile(boot, 0.025)), float(np.quantile(boot, 0.975))],
    }


def _json_value(value):
    if isinstance(value, (np.floating, float)):
        return None if not np.isfinite(value) else float(value)
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, np.bool_):
        return bool(value)
    raise TypeError(type(value).__name__)


def _submission_keys(path: Path) -> set[str]:
    return {p.stem for p in path.glob("*.npz")}


def _load_submission(path: Path) -> tuple[np.ndarray, bool]:
    with np.load(path, allow_pickle=True) as data:
        model_ca = np.asarray(data["model_ca"], dtype=float)
        ordered = bool(data["ordered"]) if "ordered" in data.files else True
    return model_ca, ordered


def _load_screened_keys(path: str | None) -> set[str] | None:
    if not path:
        return None
    with open(path, encoding="utf-8") as handle:
        data = json.load(handle)
    for key in ("unflagged", "screened", "screened_subset", "clean"):
        if isinstance(data.get(key), list):
            return set(data[key])
    if isinstance(data.get("per_protein"), dict):
        return {
            key for key, row in data["per_protein"].items()
            if not row.get("flagged", row.get("flagged_30pct", False))
        }
    raise ValueError(f"could not locate an unflagged-key list in {path}")


def _key_order(keys_file: str | None, common: set[str]) -> list[str]:
    if not keys_file:
        return sorted(common)
    with open(keys_file, newline="", encoding="utf-8-sig") as handle:
        rows = list(csv.DictReader(handle))
    if not rows:
        return sorted(common)
    col = "name" if "name" in rows[0] else next(iter(rows[0]))
    return [row[col].strip() for row in rows if row[col].strip() in common]


def _parse_model_args(values: list[str]) -> dict[str, Path]:
    out = {}
    for value in values:
        if "=" not in value:
            raise ValueError("--submission entries must be MODEL=DIR")
        name, raw = value.split("=", 1)
        path = Path(raw).expanduser()
        if not path.is_dir():
            raise FileNotFoundError(path)
        out[name.strip()] = path
    if len(out) < 2:
        raise ValueError("need at least two ordered models for a selection experiment")
    return out


def _policy_choice(rows: list[dict], field: str) -> dict | None:
    usable = [row for row in rows if row["scores"].get(field) is not None]
    usable = [
        row for row in usable
        if np.isfinite(row["scores"].get(field, float("nan")))
    ]
    if not usable:
        return None
    return sorted(usable, key=lambda row: (-row["scores"][field], row["model"]))[0]


def summarize_policies(candidate_rows: list[dict], protein_controls: dict, n_boot: int, seed: int):
    by_protein: dict[str, list[dict]] = {}
    for row in candidate_rows:
        by_protein.setdefault(row["protein"], []).append(row)

    choices = {"l2": {}, "l3_temporal": {}, "dynbench": {}}
    for protein, rows in by_protein.items():
        for policy in choices:
            selected = _policy_choice(rows, policy)
            if selected is not None:
                choices[policy][protein] = selected

    dyn_keys = sorted(choices["dynbench"])
    paired = {}
    for comparator in ("l2", "l3_temporal"):
        keys = [k for k in dyn_keys if k in choices[comparator]]
        diffs = [
            choices["dynbench"][k]["brier_calibrated"]
            - choices[comparator][k]["brier_calibrated"]
            for k in keys
        ]
        paired[f"dynbench_minus_{comparator}"] = bootstrap_mean(diffs, n_boot, seed)

    summary = {}
    total = len(by_protein)
    for policy, selected in choices.items():
        rows = list(selected.values())
        risks = [r["brier_calibrated"] for r in rows]
        skills = [
            protein_controls[r["protein"]]["iid_r2_to_r3"] - r["brier_calibrated"]
            for r in rows
        ]
        summary[policy] = {
            "coverage_n": len(rows),
            "coverage_fraction": len(rows) / max(total, 1),
            "brier": bootstrap_mean(risks, n_boot, seed),
            "absolute_skill_over_iid": bootstrap_mean(skills, n_boot, seed),
            "selected_models": {
                model: sum(r["model"] == model for r in rows)
                for model in sorted({r["model"] for r in rows})
            },
        }
    return summary, paired, choices


def risk_coverage(candidate_rows: list[dict]) -> dict:
    curves = {}
    for policy in ("l2", "l3_temporal", "dynbench"):
        ranked = sorted(
            candidate_rows,
            key=lambda row: (
                -row["scores"].get(policy, float("-inf")),
                row["protein"],
                row["model"],
            ),
        )
        curve = []
        for fraction in np.linspace(0.1, 1.0, 10):
            n = max(1, int(math.ceil(fraction * len(ranked))))
            chosen = ranked[:n]
            finite = [
                row["brier_calibrated"] for row in chosen
                if np.isfinite(row["scores"].get(policy, float("nan")))
            ]
            curve.append({
                "requested_fraction": float(fraction),
                "selected_n": len(finite),
                "mean_brier": float(np.mean(finite)) if finite else None,
            })
        curves[policy] = curve
    return curves


def run(cli: argparse.Namespace) -> dict:
    model_dirs = _parse_model_args(cli.submission)
    common = set.intersection(*(_submission_keys(path) for path in model_dirs.values()))
    keys = _key_order(cli.keys_file, common)
    if cli.max_proteins:
        keys = keys[:cli.max_proteins]
    if not keys:
        raise RuntimeError("no common submission proteins")

    spec = ContactSpec(
        threshold=cli.contact_threshold,
        min_sequence_separation=cli.min_sequence_separation,
        min_occupancy=cli.min_occupancy,
        max_occupancy=cli.max_occupancy,
        min_switches=cli.min_switches,
        min_contacts=cli.min_contacts,
        max_contacts=cli.max_contacts,
    )
    screened = _load_screened_keys(cli.screened_json)

    # Stage 1: R1 -> R2 only. R3 outcomes are not computed before this gate.
    gate_rows = []
    eligible = {}
    for key in keys:
        try:
            reps, _ = atlas_reference(cli.h5, key, cli.ca_index, None)
            if len(reps) < 3:
                continue
            r1, r2 = reps[:2]
            pairs = select_dynamic_pairs(r1, spec)
            if len(pairs) < spec.min_contacts:
                continue
            s1 = contact_states(r1, pairs, spec.threshold)
            s2 = contact_states(r2, pairs, spec.threshold)
            dynamic = operator_brier(fit_contact_operator(s1, cli.reference_lag), s2,
                                     cli.reference_lag)
            iid = operator_brier(fit_iid_operator(s1), s2, cli.reference_lag)
            gate_rows.append({
                "protein": key,
                "n_contacts": int(len(pairs)),
                "brier_dynamic": dynamic,
                "brier_iid": iid,
                "difference": dynamic - iid,
                "screened": None if screened is None else key in screened,
            })
            eligible[key] = pairs
        except Exception as exc:
            print(f"gate skip {key}: {exc}", flush=True)

    gate_stats = bootstrap_mean(
        [row["difference"] for row in gate_rows], cli.bootstrap, cli.seed
    )
    gate_pass = (
        gate_stats["n"] >= cli.min_gate_proteins
        and gate_stats["ci95"][1] is not None
        and gate_stats["ci95"][1] < 0.0
    )
    result = {
        "schema_version": "downstream-future-contacts-v1",
        "status": "REFERENCE_GATE_PASSED" if gate_pass else "NO_GO_REFERENCE_SIGNAL",
        "frozen_parameters": {
            "models": sorted(model_dirs),
            "contact_spec": spec.__dict__,
            "reference_lag_frames": cli.reference_lag,
            "reference_frame_dt_ns": cli.reference_frame_dt_ns,
            "model_lag_candidates": cli.model_lags,
            "bootstrap_resamples": cli.bootstrap,
            "seed": cli.seed,
            "minimum_gate_proteins": cli.min_gate_proteins,
            "screened_json": cli.screened_json or None,
        },
        "reference_gate": {
            "pass": gate_pass,
            "paired_dynamic_minus_iid": gate_stats,
            "per_protein": gate_rows,
        },
    }
    if not gate_pass or cli.gate_only:
        if cli.gate_only and gate_pass:
            result["status"] = "REFERENCE_GATE_PASSED_GATE_ONLY"
        return result

    # Stage 2: R3 is opened exactly once after the aggregate reference gate passes.
    candidates = []
    protein_controls = {}
    model_lags = [int(x) for x in cli.model_lags.split(",") if x.strip()]
    for index, key in enumerate(sorted(eligible)):
        pairs = eligible[key]
        reps, _ = atlas_reference(cli.h5, key, cli.ca_index, None)
        r1, r2, r3 = reps[:3]
        s2 = contact_states(r2, pairs, spec.threshold)
        s3 = contact_states(r3, pairs, spec.threshold)
        target_rate = switch_rate(s2, cli.reference_lag)
        protein_controls[key] = {
            "n_contacts": int(len(pairs)),
            "screened": None if screened is None else key in screened,
            "reference_r2_to_r3": operator_brier(
                fit_contact_operator(s2, cli.reference_lag), s3, cli.reference_lag
            ),
            "iid_r2_to_r3": operator_brier(fit_iid_operator(s2), s3, cli.reference_lag),
            "persistence_r3": persistence_brier(s3, cli.reference_lag),
            "r2_switch_rate": target_rate,
        }
        for model, directory in model_dirs.items():
            try:
                model_ca, ordered = _load_submission(directory / f"{key}.npz")
                if not ordered:
                    continue
                if model_ca.shape[1] != r1.shape[1]:
                    raise ValueError(
                        f"L mismatch model={model_ca.shape[1]} ref={r1.shape[1]}"
                    )
                sm = contact_states(model_ca, pairs, spec.threshold)
                lag, rates = choose_model_lag(sm, target_rate, model_lags)
                op = fit_contact_operator(sm, lag)
                fixed_op = fit_contact_operator(sm, 1)
                r2_report = evaluate_protein(
                    model, model_ca, None, replicates=[r1, r2],
                    n_modes=cli.n_modes, seed=cli.seed, ordered=True,
                )
                candidates.append({
                    "protein": key,
                    "model": model,
                    "n_contacts": int(len(pairs)),
                    "selected_model_lag": lag,
                    "model_switch_rates": rates,
                    "brier_calibrated": operator_brier(op, s3, cli.reference_lag),
                    "brier_fixed_lag1": operator_brier(fixed_op, s3, cli.reference_lag),
                    "scores": selection_scores(r2_report),
                    "l4_status_r1_r2": r2_report["l4_validity"]["status"],
                    "screened": None if screened is None else key in screened,
                })
            except Exception as exc:
                print(f"model skip {model}/{key}: {exc}", flush=True)
        print(f"downstream {index + 1}/{len(eligible)} {key}", flush=True)

    policy_summary, paired, _ = summarize_policies(
        candidates, protein_controls, cli.bootstrap, cli.seed
    )
    model_summary = {}
    for model in sorted(model_dirs):
        rows = [row for row in candidates if row["model"] == model]
        model_summary[model] = {
            "n": len(rows),
            "brier_calibrated": bootstrap_mean(
                [row["brier_calibrated"] for row in rows], cli.bootstrap, cli.seed
            ),
            "brier_fixed_lag1": bootstrap_mean(
                [row["brier_fixed_lag1"] for row in rows], cli.bootstrap, cli.seed
            ),
            "l4_valid_fraction_r1_r2": (
                sum(row["scores"]["l4_valid"] for row in rows) / len(rows) if rows else None
            ),
        }

    primary = paired["dynbench_minus_l2"]
    dyn_cov = policy_summary["dynbench"]["coverage_fraction"]
    decision = (
        primary["n"] >= 20
        and dyn_cov >= 0.25
        and primary["ci95"][1] is not None
        and primary["ci95"][1] < 0.0
    )
    result.update({
        "status": "GO_DOWNSTREAM_CLOSURE" if decision else "NULL_DOWNSTREAM_SELECTION",
        "protein_controls": protein_controls,
        "candidate_rows": candidates,
        "model_summary": model_summary,
        "policy_summary": policy_summary,
        "paired_policy_differences": paired,
        "risk_coverage": risk_coverage(candidates),
        "decision": {
            "go": decision,
            "requirements": {
                "reference_gate_passed": True,
                "dynbench_coverage_at_least_0.25": dyn_cov >= 0.25,
                "at_least_20_paired_proteins": primary["n"] >= 20,
                "primary_upper_ci_below_zero": (
                    primary["ci95"][1] is not None and primary["ci95"][1] < 0.0
                ),
            },
        },
    })
    return result


def selftest() -> None:
    rng = np.random.default_rng(7)
    n, k = 800, 32
    states = np.zeros((n, k), dtype=bool)
    for t in range(1, n):
        flip = rng.random(k) < 0.06
        states[t] = np.logical_xor(states[t - 1], flip)
    target = states.copy()
    good = operator_brier(fit_contact_operator(states[:400]), target[400:])
    iid = operator_brier(fit_iid_operator(states[:400]), target[400:])
    assert good < iid, (good, iid)
    lag, rates = choose_model_lag(states, switch_rate(states, 4), [1, 2, 4, 8])
    assert lag == 4, (lag, rates)

    ca = np.zeros((80, 10, 3), dtype=float)
    ca[:] = np.arange(10)[None, :, None] * np.array([3.8, 0.0, 0.0])
    ca[:, 9, 0] = np.where(np.arange(80) % 8 < 4, 2.0, 40.0)
    pairs = select_dynamic_pairs(
        ca,
        ContactSpec(min_sequence_separation=4, min_contacts=1, max_contacts=8),
    )
    assert len(pairs) >= 1

    vals = bootstrap_mean([-0.1] * 30, 200, 3)
    assert vals["ci95"][1] < 0
    print("DOWNSTREAM_FUTURE_CONTACTS_OK")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--h5")
    parser.add_argument("--submission", action="append", default=[],
                        help="repeat MODEL=DIR for each ordered model")
    parser.add_argument("--keys-file", default="")
    parser.add_argument("--screened-json", default="")
    parser.add_argument("--out", default="audits/downstream_closure/results.json")
    parser.add_argument("--ca-index", type=int, default=1)
    parser.add_argument("--n-modes", type=int, default=10)
    parser.add_argument("--contact-threshold", type=float, default=8.0)
    parser.add_argument("--min-sequence-separation", type=int, default=4)
    parser.add_argument("--min-occupancy", type=float, default=0.02)
    parser.add_argument("--max-occupancy", type=float, default=0.98)
    parser.add_argument("--min-switches", type=int, default=1)
    parser.add_argument("--min-contacts", type=int, default=16)
    parser.add_argument("--max-contacts", type=int, default=256)
    parser.add_argument("--reference-lag", type=int, default=1)
    parser.add_argument("--reference-frame-dt-ns", type=float, default=1.0)
    parser.add_argument("--model-lags", default="1,2,4,8,16")
    parser.add_argument("--bootstrap", type=int, default=2000)
    parser.add_argument("--seed", type=int, default=20260725)
    parser.add_argument("--min-gate-proteins", type=int, default=20)
    parser.add_argument("--max-proteins", type=int, default=0,
                        help="deterministic prefix cap for smoke tests; 0 uses all common keys")
    parser.add_argument("--gate-only", action="store_true")
    parser.add_argument("--selftest", action="store_true")
    cli = parser.parse_args()
    if cli.selftest:
        selftest()
        return
    if not cli.h5 or not cli.submission:
        parser.error("--h5 and repeated --submission MODEL=DIR are required")
    result = run(cli)
    out = Path(cli.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(
        json.dumps(result, indent=2, sort_keys=True, default=_json_value) + "\n",
        encoding="utf-8",
    )
    print(f"{result['status']} -> {out}")


if __name__ == "__main__":
    main()
