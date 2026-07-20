"""Build a reproducible matched-coverage leaderboard bundle.

The matched protein set is the intersection of one or more partial-coverage
models. Baselines and ordered models are recomputed on that exact set. Models
whose temporal score is NA by task can optionally remain on native coverage.
"""

from __future__ import annotations

import argparse
import json

from .bootstrap_ci import bootstrap_model_ci
from .leaderboard import scorecard


def _load(path):
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)["per_protein"]


def _summary(rows):
    card = scorecard(rows)
    return {
        "n": len(rows),
        "L2": card["L2"]["pass_informative"],
        "L3": card["L3"]["pass_informative"],
        "L3_temporal": card["L3_temporal"]["pass_informative"],
        "L4_valid": card["L4"]["valid"],
        "gap": card["like_vs_is_gap"],
        "realdyn": card["real_dynamics_pass"],
    }


def build(reports, match_on, native, board_version, n_boot=1000, seed=0):
    loaded = {name: _load(path) for name, path in reports.items()}
    missing = sorted(set(match_on) - set(loaded))
    if missing:
        raise ValueError(f"match-on models are missing reports: {missing}")

    key_sets = [{p["name"] for p in loaded[name]} for name in match_on]
    matched_keys = sorted(set.intersection(*key_sets))
    if not matched_keys:
        raise ValueError("matched coverage is empty")
    matched_key_set = set(matched_keys)

    full = {name: _summary(rows) for name, rows in loaded.items()}
    matched_rows = {}
    for name, rows in loaded.items():
        matched_rows[name] = (rows if name in native else
                              [p for p in rows if p["name"] in matched_key_set])
    matched = {name: _summary(rows) for name, rows in matched_rows.items()}

    matched_ci = {}
    for i, (name, rows) in enumerate(matched_rows.items()):
        matched_ci[name] = bootstrap_model_ci(
            rows, n_boot=n_boot, seed=seed + i
        )["realdyn"]

    match_desc = ", ".join(match_on)
    native_desc = ", ".join(sorted(native)) or "none"
    return {
        "matched_n": len(matched_keys),
        "board_version": board_version,
        "matched_on": list(match_on),
        "matched_keys": matched_keys,
        "full": full,
        "matched": matched,
        "matched_realdyn_ci": matched_ci,
        "scope_note": (
            f"Matched set is the intersection of {match_desc} coverage. "
            f"Native-coverage NA-by-task rows: {native_desc}."
        ),
        "rows_note": (
            "All ordered and baseline rows are recomputed on the common matched "
            "set. Ensemble-only rows retain native coverage because realdyn is NA "
            "by task and they enter no ordered-axis claim."
        ),
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--report", action="append", required=True,
                   metavar="name=path.json")
    p.add_argument("--match-on", action="append", required=True,
                   help="partial-coverage model defining the common set")
    p.add_argument("--native", action="append", default=[],
                   help="row retained on native coverage (repeatable)")
    p.add_argument("--board-version", default="v5")
    p.add_argument("--n-boot", type=int, default=1000)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--out", required=True)
    args = p.parse_args()

    reports = {}
    for spec in args.report:
        name, sep, path = spec.partition("=")
        if not sep or not name or not path:
            p.error(f"--report expects name=path.json, got {spec!r}")
        reports[name] = path

    bundle = build(reports, args.match_on, set(args.native),
                   args.board_version, args.n_boot, args.seed)
    with open(args.out, "w", encoding="utf-8") as fh:
        json.dump(bundle, fh, indent=1)
    print(f"wrote {args.out} (matched_n={bundle['matched_n']}, "
          f"models={len(reports)}, n_boot={args.n_boot})")


if __name__ == "__main__":
    main()
