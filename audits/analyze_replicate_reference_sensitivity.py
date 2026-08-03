"""Compare frozen class-specific verdicts with replicate-referenced sensitivity.

This is an audit only. It does not modify the frozen leaderboard. The replicate
reference remains coupled to the standard fit-replicate floor, so the output is
described as replicate-referenced rather than fully decoupled.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from dynbench.leaderboard import scorecard


def _load(path: Path) -> dict:
    with path.open(encoding="utf-8") as handle:
        return json.load(handle)


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _compact(rows: list[dict]) -> dict:
    card = scorecard(rows)
    return {
        "n_proteins": len(rows),
        "L2": card["L2"]["pass_informative"],
        "L3_temporal": card["L3_temporal"]["pass_informative"],
        "L4_valid": card["L4"]["valid"],
        "post_gate_pass_rate": card["real_dynamics_pass"],
    }


def _paired_bootstrap(
    primary: list[dict], sensitivity: list[dict], n_boot: int, seed: int
) -> dict:
    p_by_name = {row["name"]: row for row in primary}
    s_by_name = {row["name"]: row for row in sensitivity}
    names = sorted(set(p_by_name) & set(s_by_name))
    if set(p_by_name) != set(s_by_name):
        raise ValueError("Primary and sensitivity reports do not share exact coverage")

    p_rows = [p_by_name[name] for name in names]
    s_rows = [s_by_name[name] for name in names]
    fields = ("L3_temporal", "post_gate_pass_rate")
    point_p = _compact(p_rows)
    point_s = _compact(s_rows)
    rng = np.random.default_rng(seed)
    draws = {field: [] for field in fields}
    for _ in range(n_boot):
        idx = rng.integers(0, len(names), len(names))
        p_card = _compact([p_rows[i] for i in idx])
        s_card = _compact([s_rows[i] for i in idx])
        for field in fields:
            delta = s_card[field] - p_card[field]
            if math.isfinite(delta):
                draws[field].append(delta)

    out = {}
    for field in fields:
        values = np.asarray(draws[field], dtype=float)
        if len(values) != n_boot:
            raise RuntimeError(f"Undefined bootstrap draws for {field}: {len(values)}/{n_boot}")
        out[field] = {
            "primary": point_p[field],
            "replicate_referenced": point_s[field],
            "difference": point_s[field] - point_p[field],
            "ci95_low": float(np.percentile(values, 2.5)),
            "ci95_high": float(np.percentile(values, 97.5)),
            "bootstrap_draws": n_boot,
        }
    return {"n_common": len(names), "metrics": out}


def _paired_report_difference(
    first: list[dict], second: list[dict], n_boot: int, seed: int
) -> dict:
    first_by_name = {row["name"]: row for row in first}
    second_by_name = {row["name"]: row for row in second}
    names = sorted(set(first_by_name) & set(second_by_name))
    if not names:
        raise ValueError("paired reports have no shared proteins")
    first_rows = [first_by_name[name] for name in names]
    second_rows = [second_by_name[name] for name in names]
    fields = ("L3_temporal", "post_gate_pass_rate")
    point_first = _compact(first_rows)
    point_second = _compact(second_rows)
    rng = np.random.default_rng(seed)
    draws = {field: np.empty(n_boot, dtype=float) for field in fields}
    for draw in range(n_boot):
        idx = rng.integers(0, len(names), len(names))
        a = _compact([first_rows[i] for i in idx])
        b = _compact([second_rows[i] for i in idx])
        for field in fields:
            draws[field][draw] = a[field] - b[field]
    return {
        "n_common": len(names),
        "first_minus_second": {
            field: {
                "first": point_first[field],
                "second": point_second[field],
                "difference": point_first[field] - point_second[field],
                "ci95_low": float(np.percentile(draws[field], 2.5)),
                "ci95_high": float(np.percentile(draws[field], 97.5)),
            }
            for field in fields
        },
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--primary-confrover", type=Path, required=True)
    parser.add_argument("--primary-mdgen", type=Path, required=True)
    parser.add_argument("--sensitivity-confrover", type=Path, required=True)
    parser.add_argument("--sensitivity-mdgen", type=Path, required=True)
    parser.add_argument("--controls", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--bootstrap", type=int, default=2000)
    parser.add_argument("--seed", type=int, default=20260801)
    args = parser.parse_args()

    paths = {
        "primary_confrover": args.primary_confrover,
        "primary_mdgen": args.primary_mdgen,
        "sensitivity_confrover": args.sensitivity_confrover,
        "sensitivity_mdgen": args.sensitivity_mdgen,
        "controls": args.controls,
    }
    payloads = {key: _load(path) for key, path in paths.items()}
    controls = payloads["controls"]["reports"]
    confrover_rows = payloads["sensitivity_confrover"]["per_protein"]
    mdgen_rows = payloads["sensitivity_mdgen"]["per_protein"]
    oracle_rows = controls["classical_md"]["per_protein"]
    floor_rows = controls["iid_equilibrium"]["per_protein"]
    result = {
        "schema_version": "replicate-reference-sensitivity-analysis-v1",
        "status": "audit_only_frozen_board_unchanged",
        "reference_definition": (
            "Genuinely temporal metrics use the standard replicate oracle as the "
            "operational reference while retaining the standard pooled fit-replicate floor."
        ),
        "fully_decoupled": False,
        "bootstrap": {"resamples": args.bootstrap, "seed": args.seed, "unit": "protein"},
        "models": {
            "ConfRover": _paired_bootstrap(
                payloads["primary_confrover"]["per_protein"],
                payloads["sensitivity_confrover"]["per_protein"],
                args.bootstrap,
                args.seed,
            ),
            "MDGen": _paired_bootstrap(
                payloads["primary_mdgen"]["per_protein"],
                payloads["sensitivity_mdgen"]["per_protein"],
                args.bootstrap,
                args.seed + 1,
            ),
        },
        "replicate_referenced_controls": {
            key: _compact(value["per_protein"]) for key, value in controls.items()
        },
        "replicate_referenced_paired_brackets": {
            "ConfRover_minus_iid_floor": _paired_report_difference(
                confrover_rows, floor_rows, args.bootstrap, args.seed + 10
            ),
            "oracle_minus_ConfRover": _paired_report_difference(
                oracle_rows, confrover_rows, args.bootstrap, args.seed + 11
            ),
            "MDGen_minus_iid_floor": _paired_report_difference(
                mdgen_rows, floor_rows, args.bootstrap, args.seed + 12
            ),
            "oracle_minus_MDGen": _paired_report_difference(
                oracle_rows, mdgen_rows, args.bootstrap, args.seed + 13
            ),
        },
        "inputs": {
            key: {"path": str(path), "sha256": _sha256(path), "bytes": path.stat().st_size}
            for key, path in paths.items()
        },
        "claim_boundary": [
            "This sensitivity tests whether conclusions depend on class-specific operational references.",
            "It is not a fully fit-decoupled replicate analysis.",
            "It does not replace any frozen leaderboard value.",
        ],
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", encoding="utf-8", newline="\n") as handle:
        json.dump(result, handle, indent=2, allow_nan=False)
        handle.write("\n")


if __name__ == "__main__":
    main()
