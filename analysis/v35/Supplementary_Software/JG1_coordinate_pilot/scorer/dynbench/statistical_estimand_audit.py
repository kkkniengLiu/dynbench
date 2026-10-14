"""Compare pooled metric-cell and equal-protein estimands for frozen reports.

The production L2/L3 score pools informative protein-metric cells. This audit reports
that existing estimand alongside an equal-protein alternative and Wilson intervals for
the binary realdyn pass fraction.
"""

import argparse
import json
import math

import numpy as np

from dynbench.leaderboard import _PASS, _layer_metrics, scorecard
from dynbench.metrics import TEMPORAL_METRICS


def _protein_fraction(row, metrics):
    verdicts = [
        row["metrics"].get(metric, {}).get("verdict")
        for metric in metrics
    ]
    informative = [
        verdict for verdict in verdicts
        if verdict and verdict not in ("NA", "SATURATED")
    ]
    if not informative:
        return None
    return sum(verdict in _PASS for verdict in informative) / len(informative)


def _bootstrap_mean(values, n_boot, seed):
    values = np.asarray(values, float)
    if len(values) == 0:
        return None
    rng = np.random.default_rng(seed)
    draws = np.empty(n_boot, float)
    for index in range(n_boot):
        draws[index] = values[rng.integers(0, len(values), len(values))].mean()
    return [
        float(np.quantile(draws, 0.025)),
        float(np.quantile(draws, 0.975)),
    ]


def _wilson(successes, total, z=1.959963984540054):
    if total == 0:
        return None
    p = successes / total
    denom = 1 + z * z / total
    centre = (p + z * z / (2 * total)) / denom
    radius = z * math.sqrt(p * (1 - p) / total + z * z / (4 * total * total)) / denom
    return [max(0.0, centre - radius), min(1.0, centre + radius)]


def audit_report(path, n_boot, seed):
    with open(path) as handle:
        report = json.load(handle)
    rows = report["per_protein"]
    card = scorecard(rows)
    metrics = {
        "L2": _layer_metrics("L2"),
        "L3_class_B": _layer_metrics("L3"),
        "L3_temporal": [
            metric for metric in _layer_metrics("L3")
            if metric in TEMPORAL_METRICS
        ],
    }
    estimands = {}
    for name, selected in metrics.items():
        fractions = [
            value for value in (_protein_fraction(row, selected) for row in rows)
            if value is not None
        ]
        pooled_key = "L3_temporal" if name == "L3_temporal" else (
            "L3" if name == "L3_class_B" else name
        )
        estimands[name] = {
            "pooled_informative_cell_fraction": card[pooled_key]["pass_informative"],
            "equal_protein_mean": float(np.mean(fractions)) if fractions else None,
            "equal_protein_bootstrap_ci": _bootstrap_mean(fractions, n_boot, seed),
            "n_proteins_with_informative_metrics": len(fractions),
        }
    rd = card["real_dynamics_pass"]
    rd_n = card["real_dynamics_n"]
    rd_success = int(round(rd * rd_n)) if rd == rd else 0
    return {
        "n_report_rows": len(rows),
        "estimands": estimands,
        "realdyn": {
            "fraction": rd if rd == rd else None,
            "successes": rd_success,
            "n": rd_n,
            "wilson_95_ci": _wilson(rd_success, rd_n),
            "interpretation": (
                "Wilson interval describes binomial uncertainty beyond the observed board. "
                "The published protein bootstrap instead describes finite-board resampling."
            ),
        },
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--report", action="append", required=True,
                        help="NAME=report.json; may be supplied more than once")
    parser.add_argument("--n_boot", type=int, default=2000)
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--out", required=True)
    args = parser.parse_args()
    result = {
        "schema_version": "dynbench-statistical-estimand-audit-v1",
        "n_boot": args.n_boot,
        "seed": args.seed,
        "models": {},
    }
    for item in args.report:
        if "=" not in item:
            raise SystemExit("--report must be NAME=path")
        name, path = item.split("=", 1)
        result["models"][name] = audit_report(path, args.n_boot, args.seed)
    with open(args.out, "w") as handle:
        json.dump(result, handle, indent=2)
    for name, audit in result["models"].items():
        print(name, json.dumps(audit, sort_keys=True))


if __name__ == "__main__":
    main()
