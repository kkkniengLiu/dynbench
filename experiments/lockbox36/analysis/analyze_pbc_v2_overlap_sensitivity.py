#!/usr/bin/env python3
"""Sensitivity of Lockbox-36 PBC-v2 results to disclosed-training overlap flags."""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def interval(values: list[float]) -> list[float]:
    return [float(value) for value in np.percentile(values, [2.5, 97.5])]


def summarize(values: dict[str, float], ids: list[str], rng: np.random.Generator) -> dict:
    array = np.asarray([values[candidate] for candidate in ids], dtype=float)
    boot = [float(array[rng.integers(0, len(array), len(array))].mean()) for _ in range(2000)]
    return {"n": len(ids), "point": float(array.mean()), "ci95": interval(boot)}


def paired(left: dict[str, float], right: dict[str, float], ids: list[str], rng: np.random.Generator) -> dict:
    differences = np.asarray([left[candidate] - right[candidate] for candidate in ids], dtype=float)
    boot = [
        float(differences[rng.integers(0, len(differences), len(differences))].mean())
        for _ in range(2000)
    ]
    return {"n": len(ids), "point": float(differences.mean()), "ci95": interval(boot)}


def scope_values(audit: dict, scope: str, model: str) -> dict[str, float]:
    rows = audit[scope][model]["per_protein"]
    if scope == "broad":
        return {
            candidate: float(row["category"] == "post_gate_pass")
            for candidate, row in rows.items()
        }
    return {candidate: float(row["mean_post_gate_pass"]) for candidate, row in rows.items()}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--failure-mode-audit", type=Path, required=True)
    parser.add_argument("--overlap-screen", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    audit = json.loads(args.failure_mode_audit.read_text(encoding="utf-8"))
    screen = json.loads(args.overlap_screen.read_text(encoding="utf-8"))
    if audit.get("status") != "PASS" or screen.get("n_candidates") != 36:
        raise ValueError("invalid audit input")
    flagged = sorted(screen["flagged"])
    screen_ids = {row["polymer_entity_id"] for row in screen["per_candidate"]}
    results = {}
    for scope in ("broad", "deep"):
        confrover = scope_values(audit, scope, "confrover")
        mdgen = scope_values(audit, scope, "mdgen")
        ids = sorted(set(confrover) & set(mdgen))
        if scope == "broad" and set(ids) != screen_ids:
            raise ValueError("overlap screen does not cover the frozen Broad set exactly")
        unflagged = [candidate for candidate in ids if candidate not in flagged]
        rng = np.random.default_rng(0)
        results[scope] = {
            "flagged_in_scope": sorted(set(ids) & set(flagged)),
            "full": {
                "confrover": summarize(confrover, ids, rng),
                "mdgen": summarize(mdgen, ids, rng),
                "confrover_minus_mdgen": paired(confrover, mdgen, ids, rng),
            },
            "unflagged": {
                "confrover": summarize(confrover, unflagged, rng),
                "mdgen": summarize(mdgen, unflagged, rng),
                "confrover_minus_mdgen": paired(confrover, mdgen, unflagged, rng),
            },
        }

    payload = {
        "schema_version": "lockbox36-pbc-v2-training-overlap-sensitivity",
        "status": "PASS",
        "screen_definition": {
            "identity_minimum": screen["threshold_identity"],
            "query_coverage_minimum": screen["minimum_query_coverage"],
            "training_corpora": screen["training_corpora"],
            "flagged": flagged,
        },
        "source_hashes": {
            "failure_mode_audit": sha256(args.failure_mode_audit),
            "overlap_screen": sha256(args.overlap_screen),
        },
        "results": results,
        "claim_boundary": (
            "This post-result sensitivity removes candidates flagged against the disclosed "
            "ATLAS or mdCATH sequence corpora. It does not prove absence of overlap with "
            "undisclosed or unavailable training data."
        ),
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8", newline="\n")
    print(f"PBC_V2_OVERLAP_SENSITIVITY_PASS {args.out}")


if __name__ == "__main__":
    main()
