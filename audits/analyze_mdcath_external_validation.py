"""Protein-bootstrap analysis for the mdCATH ConfRover validation arm."""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from audits.analyze_replicate_reference_sensitivity import _compact


FIELDS = ("L3_temporal", "post_gate_pass_rate")


def load(path: Path) -> dict:
    with path.open(encoding="utf-8") as handle:
        return json.load(handle)


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def paired(first: list[dict], second: list[dict], draws: int, seed: int) -> dict:
    a = {row["name"]: row for row in first}
    b = {row["name"]: row for row in second}
    if a.keys() != b.keys() or not a:
        raise ValueError("paired reports must have identical non-empty protein coverage")
    names = sorted(a)
    a_rows = [a[name] for name in names]
    b_rows = [b[name] for name in names]
    point_a, point_b = _compact(a_rows), _compact(b_rows)
    rng = np.random.default_rng(seed)
    samples = {field: np.empty(draws, dtype=float) for field in FIELDS}
    for draw in range(draws):
        idx = rng.integers(0, len(names), len(names))
        ca = _compact([a_rows[i] for i in idx])
        cb = _compact([b_rows[i] for i in idx])
        for field in FIELDS:
            samples[field][draw] = ca[field] - cb[field]
    return {
        "n_common": len(names),
        "first_minus_second": {
            field: {
                "first": point_a[field],
                "second": point_b[field],
                "difference": point_a[field] - point_b[field],
                "ci95_low": float(np.percentile(samples[field], 2.5)),
                "ci95_high": float(np.percentile(samples[field], 97.5)),
            }
            for field in FIELDS
        },
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--primary", type=Path, required=True)
    parser.add_argument("--sensitivity", type=Path, required=True)
    parser.add_argument("--controls", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--bootstrap", type=int, default=2000)
    parser.add_argument("--seed", type=int, default=20260801)
    args = parser.parse_args()
    primary = load(args.primary)
    sensitivity = load(args.sensitivity)
    controls_payload = load(args.controls)
    oracle = controls_payload["reports"]["classical_md"]
    floor = controls_payload["reports"]["iid_equilibrium"]
    result = {
        "schema_version": "dynbench-mdcath-external-validation-v1",
        "dataset": "mdCATH-82",
        "contract": "4 ns per frame; 110 model frames; five reference replicates",
        "bootstrap": {"resamples": args.bootstrap, "seed": args.seed, "unit": "protein"},
        "scorecards": {
            "class_specific_model": _compact(primary["per_protein"]),
            "replicate_referenced_model": _compact(sensitivity["per_protein"]),
            "replicate_referenced_oracle": _compact(oracle["per_protein"]),
            "replicate_referenced_iid_floor": _compact(floor["per_protein"]),
        },
        "paired_comparisons": {
            "replicate_referenced_minus_class_specific_model": paired(
                sensitivity["per_protein"], primary["per_protein"], args.bootstrap, args.seed
            ),
            "replicate_referenced_model_minus_iid_floor": paired(
                sensitivity["per_protein"], floor["per_protein"], args.bootstrap, args.seed + 1
            ),
            "oracle_minus_replicate_referenced_model": paired(
                oracle["per_protein"], sensitivity["per_protein"], args.bootstrap, args.seed + 2
            ),
        },
        "inputs": {
            name: {"path": str(path), "sha256": sha256(path), "bytes": path.stat().st_size}
            for name, path in {
                "primary": args.primary,
                "sensitivity": args.sensitivity,
                "controls": args.controls,
            }.items()
        },
        "claim_boundary": [
            "This is an external model-level validation for ConfRover only, not a second leaderboard.",
            "The 4-ns output is the completed primary mdCATH rollout; the failed stride-100 generation attempt supplies no sensitivity result.",
            "The replicate-referenced audit is floor-coupled and does not replace the frozen ATLAS scorecard.",
        ],
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", encoding="utf-8", newline="\n") as handle:
        json.dump(result, handle, indent=2, allow_nan=False)
        handle.write("\n")


if __name__ == "__main__":
    main()
