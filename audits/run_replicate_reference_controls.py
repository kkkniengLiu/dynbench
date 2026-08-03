"""Score the 1-ns replicate and shuffled controls under replicate-referenced L3.

This is an audit branch. It does not mutate the frozen metric-specific board.
"""

import argparse
from concurrent.futures import ProcessPoolExecutor
import glob
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from dynbench.baselines import classical_md, iid_equilibrium
from dynbench.leaderboard import build_leaderboard
from dynbench.protocol import aggregate, evaluate_protein
from dynbench.run import _load_protein


def _json_safe(value):
    if isinstance(value, dict):
        return {key: _json_safe(item) for key, item in value.items()}
    if isinstance(value, list):
        return [_json_safe(item) for item in value]
    if isinstance(value, (float, np.floating)) and not np.isfinite(value):
        return None
    if isinstance(value, np.generic):
        return value.item()
    return value


def _score_path(task):
    path, n_modes, seed, clash_abs_ceiling = task
    name, _model, _ref, reps, _bb, rep_bb, _ordered, _contract = _load_protein(path)
    if reps is None or len(reps) < 3:
        raise RuntimeError(f"{name}: expected at least three reference replicates")
    fit = [np.asarray(rep, float) for rep in reps[:-1]]
    n_frames = len(reps[-1])
    generators = {
        "classical_md": classical_md(fit, 0),
        "iid_equilibrium": iid_equilibrium(
            fit, n_frames, rng=np.random.default_rng(seed)
        ),
    }
    output = {}
    for label, prediction in generators.items():
        result = evaluate_protein(
            name,
            prediction,
            None,
            replicates=reps,
            n_modes=n_modes,
            seed=seed,
            replicates_backbone=rep_bb,
            ordered=True,
            validity_options={
                "clash_statistic": "pair_rate",
                "clash_abs_ceiling": clash_abs_ceiling,
            },
            temporal_operational_reference="replicate_standard_floor",
        )
        if result["errors"]:
            raise RuntimeError(f"{name}/{label}: {result['errors']}")
        output[label] = result
    return output


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input-dir", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--n-modes", type=int, default=10)
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--clash-abs-ceiling", type=float, required=True)
    parser.add_argument("--workers", type=int, default=8)
    args = parser.parse_args()

    files = sorted(glob.glob(os.path.join(args.input_dir, "*.npz")))
    if not files:
        raise SystemExit(f"no npz files in {args.input_dir}")

    if args.workers < 1:
        raise SystemExit("--workers must be at least 1")
    tasks = [
        (path, args.n_modes, args.seed, args.clash_abs_ceiling) for path in files
    ]
    rows = {"classical_md": [], "iid_equilibrium": []}
    if args.workers == 1:
        for pair in map(_score_path, tasks):
            for label in rows:
                rows[label].append(pair[label])
    else:
        with ProcessPoolExecutor(max_workers=args.workers) as executor:
            for pair in executor.map(_score_path, tasks):
                for label in rows:
                    rows[label].append(pair[label])

    payload = {
        "schema_version": "replicate-reference-sensitivity-v1",
        "estimand": "replicate-referenced temporal verdicts with standard pooled floor",
        "claim_boundary": (
            "audit-only and floor-coupled; does not replace the frozen metric-specific board"
        ),
        "source_input_dir": os.path.abspath(args.input_dir),
        "n_modes": args.n_modes,
        "seed": args.seed,
        "workers": args.workers,
        "reports": {
            label: {
                "summary": aggregate(results),
                "scorecard": build_leaderboard({label: results})[label],
                "per_protein": results,
            }
            for label, results in rows.items()
        },
    }
    with open(args.out, "w", encoding="utf-8", newline="\n") as handle:
        json.dump(_json_safe(payload), handle, indent=2, allow_nan=False)
    print(
        "CONTROLS_COMPLETE",
        f"proteins={len(files)}",
        f"out={args.out}",
    )


if __name__ == "__main__":
    main()
