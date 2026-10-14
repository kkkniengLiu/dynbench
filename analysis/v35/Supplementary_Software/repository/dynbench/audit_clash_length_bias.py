"""Audit the frozen Layer-4 clash statistic for protein-length dependence.

This script does not alter a frozen verdict. It compares the production statistic
(`fraction of frames with any clash`) with a length-normalized pair violation rate and
reports how a proposed pair-rate guardrail would change status.
"""

import argparse
import json
import os

import numpy as np

from dynbench.validity import (
    CLASH_ABS_CEIL,
    CLASH_THRESH,
    ENV_MARGIN,
    clash_statistics,
)


def _rep_key(key):
    tail = key.rsplit("_", 1)[-1]
    return int(tail) if tail.isdigit() else 0


def _rank_average(values):
    values = np.asarray(values, float)
    order = np.argsort(values, kind="mergesort")
    ranks = np.empty(len(values), float)
    start = 0
    while start < len(values):
        end = start + 1
        while end < len(values) and values[order[end]] == values[order[start]]:
            end += 1
        ranks[order[start:end]] = 0.5 * (start + end - 1) + 1.0
        start = end
    return ranks


def _spearman(x, y):
    if len(x) < 3:
        return None
    rx, ry = _rank_average(x), _rank_average(y)
    if np.std(rx) == 0 or np.std(ry) == 0:
        return None
    return float(np.corrcoef(rx, ry)[0, 1])


def audit_dir(path, pair_abs_ceiling):
    rows = []
    for filename in sorted(os.listdir(path)):
        if not filename.endswith(".npz"):
            continue
        full = os.path.join(path, filename)
        with np.load(full, allow_pickle=True) as data:
            model = np.asarray(data["model_ca"], float)
            rep_keys = sorted(
                (k for k in data.files
                 if k.startswith("rep_") and not k.startswith("rep_bb")),
                key=_rep_key,
            )
            refs = [np.asarray(data[k], float) for k in rep_keys]
            if not refs:
                refs = [np.asarray(data["ref_ca"], float)]
        old_model, pair_model = clash_statistics(model)
        ref_stats = [clash_statistics(ref) for ref in refs]
        old_refs = [item[0] for item in ref_stats]
        pair_refs = [item[1] for item in ref_stats]
        old_threshold = max(max(old_refs) * (1 + ENV_MARGIN), CLASH_ABS_CEIL)
        pair_threshold = max(max(pair_refs) * (1 + ENV_MARGIN), pair_abs_ceiling)
        rows.append({
            "protein": os.path.splitext(filename)[0],
            "length": int(model.shape[1]),
            "model_frames": int(model.shape[0]),
            "old_frame_any_model": old_model,
            "old_frame_any_ref_max": max(old_refs),
            "old_threshold": old_threshold,
            "old_fail": bool(old_model > old_threshold),
            "pair_rate_model": pair_model,
            "pair_rate_ref_max": max(pair_refs),
            "pair_rate_threshold": pair_threshold,
            "pair_rate_fail": bool(pair_model > pair_threshold),
        })
    lengths = [r["length"] for r in rows]
    summary = {
        "n": len(rows),
        "pair_abs_ceiling": pair_abs_ceiling,
        "old_fail_n": sum(r["old_fail"] for r in rows),
        "pair_rate_fail_n": sum(r["pair_rate_fail"] for r in rows),
        "status_flip_n": sum(r["old_fail"] != r["pair_rate_fail"] for r in rows),
        "old_threshold_ge_1_n": sum(r["old_threshold"] >= 1.0 for r in rows),
        "spearman_length_vs_old_ref_max": _spearman(
            lengths, [r["old_frame_any_ref_max"] for r in rows]
        ),
        "spearman_length_vs_old_threshold": _spearman(
            lengths, [r["old_threshold"] for r in rows]
        ),
        "spearman_length_vs_pair_ref_max": _spearman(
            lengths, [r["pair_rate_ref_max"] for r in rows]
        ),
    }
    return {"summary": summary, "per_protein": rows}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--submission", action="append", required=True,
                        help="NAME=directory; may be supplied more than once")
    parser.add_argument("--pair_abs_ceiling", type=float, default=0.001)
    parser.add_argument("--out", required=True)
    args = parser.parse_args()
    result = {
        "schema_version": "dynbench-clash-length-audit-v1",
        "status": "diagnostic_only_not_a_frozen_verdict",
        "clash_distance_angstrom": CLASH_THRESH,
        "models": {},
    }
    for item in args.submission:
        if "=" not in item:
            raise SystemExit("--submission must be NAME=directory")
        name, path = item.split("=", 1)
        result["models"][name] = audit_dir(path, args.pair_abs_ceiling)
    with open(args.out, "w") as handle:
        json.dump(result, handle, indent=2)
    print(json.dumps({k: v["summary"] for k, v in result["models"].items()}, indent=2))


if __name__ == "__main__":
    main()
