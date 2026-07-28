"""Layer-4 guardrail threshold sweep on the frozen v8 board (pure post-hoc replay).

A reviewer can object that Layer-4 validity is an artefact of the guardrail constants
that validity.py hard-codes.  The frozen per-protein reports already store every input
the guardrail decision consumes -- each metric's model_raw alongside the reference
envelope (ref_min, ref_max) and the reference-calibrated absolute clash ceiling -- so
the status can be replayed exactly across a grid of constants without re-scoring a
single trajectory.

Swept constants (validity.py names in brackets):

    env_margin    envelope tolerance for clash / bad-bond      [ENV_MARGIN,    0.5]
    ceil_scale    multiplier on the calibrated clash ceiling   [--,            1.0]
    drift_margin  envelope tolerance for the drift ratio       [--,            0.5]
    cold_frac     RMSF too-cold fraction                       [COLD_FRAC,     0.5]
    hot_frac      RMSF too-hot fraction                        [HOT_FRAC,      2.0]

Gate: at the frozen defaults the replay must reproduce every L4_valid point estimate in
leaderboard_ci.json, otherwise the sweep describes something other than the board and
the script aborts.

Run:  python audits/l4_guardrail_sweep.py
"""
from __future__ import annotations

import json
import math
import os
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
# public release layout keeps the board at the repo root; the working tree keeps it
# under submission_NMI/.
BOARD = ROOT / "frozen_board_v8"
if not BOARD.is_dir():
    BOARD = ROOT / "submission_NMI" / "frozen_board_v8"
OUT = HERE / "l4_guardrail_sweep.json" if (ROOT / "frozen_board_v8").is_dir() \
    else HERE / "l4_guardrail_sweep_v8.json"

# board row -> report file inside frozen_board_v8/
ROWS = {
    "classical_md": "classical_md_report.json",
    "tica_ou": "tica_ou_report.json",
    "msm_generative": "msm_generative_report.json",
    "iid_equilibrium": "iid_equilibrium_report.json",
    "bioemu": "bioemu_report.json",
    "p2dflow": "p2dflow_report.json",
    "str2str": "str2str_report.json",
    "confrover": "confrover_report.json",
    "mdgen": "mdgen_report.json",
    "marsfm": "marsfm_report.json",
    "protdyn": "protdyn_dynamics_report.json",
    "biokinema": "biokinema_report.json",
}

DEFAULTS = dict(env_margin=0.5, ceil_scale=1.0, drift_margin=0.5,
                cold_frac=0.5, hot_frac=2.0)
DRIFT_ABS_CEIL = 2.0        # validity.DRIFT_ABS_CEIL
BAD_BOND_ABS_CEIL = 0.02    # validity.BAD_BOND_ABS_CEIL
RAMA_ENV_MARGIN = 0.05      # validity.RAMA_ENV_MARGIN (additive; not swept)

SWEEPS = {
    "env_margin": [0.25, 0.5, 0.75, 1.0, 1.5],
    "ceil_scale": [0.25, 0.5, 1.0, 2.0, 4.0],
    "drift_margin": [0.25, 0.5, 1.0, 2.0],
    "cold_frac": [0.3, 0.4, 0.5, 0.6, 0.7],
    "hot_frac": [1.5, 2.0, 2.5, 3.0],
}


def per_protein(fname):
    d = json.loads((BOARD / fname).read_text(encoding="utf-8"))
    return d["per_protein"]


def replay_status(l4, *, env_margin, ceil_scale, drift_margin, cold_frac, hot_frac):
    """Re-derive validity.summarize_validity()'s status from the stored raw values."""
    m = l4.get("metrics") or {}
    if not m:
        return "NA_BY_DESIGN"
    ceiling = float((l4.get("guardrail_contract") or {}).get(
        "clash_abs_ceiling", float("nan"))) * ceil_scale

    geom_fail = False
    for k in ("clash_frac", "clash_pair_rate", "ca_bad_bond", "rama_outlier"):
        e = m.get(k)
        if not e:
            continue
        if k in ("clash_frac", "clash_pair_rate"):
            thr = max(e["ref_max"] * (1 + env_margin), ceiling)
        elif k == "ca_bad_bond":
            thr = max(e["ref_max"] * (1 + env_margin), BAD_BOND_ABS_CEIL)
        else:
            thr = e["ref_max"] + RAMA_ENV_MARGIN
        if e["model_raw"] > thr:
            geom_fail = True

    r = m.get("rmsf_spread")
    too_cold = bool(r) and r["model_raw"] < r["ref_min"] * cold_frac
    too_hot = bool(r) and r["model_raw"] > r["ref_max"] * hot_frac

    dd = m.get("drift_ratio")
    drift_fail = bool(dd) and dd["model_raw"] > max(
        dd["ref_max"] * (1 + drift_margin), DRIFT_ABS_CEIL)

    if geom_fail:
        return "INVALID_GEOMETRY"
    if drift_fail or too_hot:
        return "TOO_HOT_OR_DIVERGED"
    if too_cold:
        return "TOO_COLD"
    return "VALID"


def l4_fraction(entries, **knobs):
    n = ok = 0
    for e in entries:
        st = replay_status(e.get("l4_validity") or {}, **knobs)
        if st == "NA_BY_DESIGN":
            continue
        n += 1
        ok += (st == "VALID")
    return (ok / n if n else float("nan")), n


def main():
    board = json.loads((BOARD / "leaderboard_ci.json").read_text(encoding="utf-8"))
    data = {row: per_protein(f) for row, f in ROWS.items()}

    print("=== replay check at frozen defaults (must match leaderboard_ci.json) ===")
    bad = []
    for row, entries in data.items():
        frac, n = l4_fraction(entries, **DEFAULTS)
        want = board[row]["L4_valid"]["point"]
        agree = math.isclose(round(frac, 3), want, abs_tol=1.5e-3)
        print(f"  {row:16s} replay={frac:.3f} (n={n:3d})  board={want:.3f}  "
              f"{'OK' if agree else 'MISMATCH'}")
        if not agree:
            bad.append(row)
    if bad:
        raise SystemExit(f"\nABORT: replay disagrees with the frozen board for {bad}.")

    out = {"defaults": DEFAULTS, "replay_check": "PASS",
           "n_rows_reproduced": len(data), "sweeps": {}}
    for knob, values in SWEEPS.items():
        print(f"\n=== sweep {knob} (others at their frozen value) ===")
        print("  " + f"{'row':16s}" + "".join(f"{v:>9}" for v in values))
        out["sweeps"][knob] = {"values": values, "rows": {}}
        for row in ROWS:
            fr = []
            for v in values:
                knobs = dict(DEFAULTS, **{knob: v})
                fr.append(round(l4_fraction(data[row], **knobs)[0], 3))
            out["sweeps"][knob]["rows"][row] = fr
            print("  " + f"{row:16s}" + "".join(f"{x:>9.3f}" for x in fr))

    OUT.write_text(json.dumps(out, indent=1), encoding="utf-8")
    print(f"\nwrote {OUT}")


if __name__ == "__main__":
    main()
