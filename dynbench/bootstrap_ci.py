"""Protein-level bootstrap confidence intervals for the frozen leaderboard.

Reconstructs the `leaderboard_ci.json` bundle (v1 manifest spec:
"protein-level bootstrap 1000x, 95% percentile"). Each model's report holds a
`per_protein` list of `evaluate_protein` dicts on the SAME frozen split. We resample
that list with replacement `n_boot` times, recompute the scorecard on each resample,
and report point (full-data) + [2.5, 97.5] percentile bounds for the five headline
fields:

    L2       = scorecard L2 pass_informative      (ensemble learnability)
    L3       = scorecard L3 pass_informative      (kinetic learnability)
    L4_valid = scorecard L4 valid fraction        (physical validity)
    gap      = like_vs_is_gap = L2 - L3           (the 'looks like vs is' axis)
    realdyn  = real_dynamics_pass (L4-gated)      (null for unordered ensembles)

The point value comes from the full per_protein list (NOT a bootstrap mean), so it
matches the report's stored scorecard exactly. A field whose point is NaN (realdyn on
an ensemble model) is emitted as null/null/null.

CLI:
    python -m dynbench.bootstrap_ci \
        --report classical_md=classical_md_report.json \
        --report bioemu=bioemu_report.json ... \
        --out leaderboard_ci.json --n_boot 1000 --seed 0
"""

import argparse
import json

import numpy as np

from .leaderboard import scorecard

# Field name in leaderboard_ci.json -> extractor from a scorecard dict.
_FIELDS = {
    "L2": lambda c: c["L2"]["pass_informative"],
    "L3": lambda c: c["L3"]["pass_informative"],
    # the statistic realdyn actually gates on (class B minus the order-invariant
    # anm_disp_w1); null for an unordered ensemble, which defines no temporal metric
    "L3_temporal": lambda c: c["L3_temporal"]["pass_informative"],
    "L4_valid": lambda c: c["L4"]["valid"],
    "gap": lambda c: c["like_vs_is_gap"],
    "realdyn": lambda c: c["real_dynamics_pass"],
    # sensitivity arm: realdyn with DATA-LIMITED proteins dropped from the denominator
    "realdyn_excl_data_limited": lambda c: c["real_dynamics_pass_excl_data_limited"],
}


def _cell(point, boots):
    """point/lo/hi cell. NaN point -> null cell (e.g. realdyn on an ensemble model)."""
    if point is None or not np.isfinite(point):
        return {"point": None, "lo": None, "hi": None}
    b = np.asarray([x for x in boots if x is not None and np.isfinite(x)], float)
    if b.size == 0:
        return {"point": round(float(point), 3), "lo": None, "hi": None}
    return {"point": round(float(point), 3),
            "lo": round(float(np.percentile(b, 2.5)), 3),
            "hi": round(float(np.percentile(b, 97.5)), 3)}


def bootstrap_model_ci(per_protein, n_boot=1000, seed=0):
    """Protein-level percentile-bootstrap CI for one model's per_protein list.

    Returns {field: {point, lo, hi}} for the five headline fields. The point is the
    full-data scorecard; bounds are the [2.5, 97.5] percentiles over n_boot resamples
    of the protein list (with replacement, same n)."""
    rng = np.random.default_rng(seed)
    per_protein = list(per_protein)
    n = len(per_protein)
    point_card = scorecard(per_protein)
    points = {f: fn(point_card) for f, fn in _FIELDS.items()}

    boots = {f: [] for f in _FIELDS}
    for _ in range(n_boot):
        idx = rng.integers(0, n, n)
        card = scorecard([per_protein[i] for i in idx])
        for f, fn in _FIELDS.items():
            boots[f].append(fn(card))

    return {f: _cell(points[f], boots[f]) for f in _FIELDS}


def build_leaderboard_ci(model_reports, n_boot=1000, seed=0):
    """model_reports = {name: per_protein_list}. Returns the leaderboard_ci.json dict.

    Each model gets its own deterministic RNG stream (seed + index) so the bundle is
    reproducible and independent of model ordering / count."""
    out = {}
    for i, (name, per_protein) in enumerate(model_reports.items()):
        out[name] = bootstrap_model_ci(per_protein, n_boot=n_boot, seed=seed + i)
    return out


def _load_per_protein(path):
    with open(path) as fh:
        return json.load(fh)["per_protein"]


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--report", action="append", required=True, metavar="name=path.json",
                   help="model report (repeatable); order sets the CI table order")
    p.add_argument("--out", required=True)
    p.add_argument("--n_boot", type=int, default=1000)
    p.add_argument("--seed", type=int, default=0)
    a = p.parse_args()

    model_reports = {}
    for spec in a.report:
        name, _, path = spec.partition("=")
        if not path:
            p.error(f"--report expects name=path.json, got {spec!r}")
        model_reports[name] = _load_per_protein(path)

    ci = build_leaderboard_ci(model_reports, n_boot=a.n_boot, seed=a.seed)
    with open(a.out, "w") as fh:
        json.dump(ci, fh, indent=1)
    print(f"wrote {a.out} ({len(ci)} models, n_boot={a.n_boot}, seed={a.seed})")


if __name__ == "__main__":
    main()
