"""CLI entry for the dynamics-learnability benchmark.

Model-agnostic input contract — one .npz per protein in --input_dir:
    model_ca : (T, L, 3)      model's generated CA trajectory/ensemble
    ref_ca   : (T_ref, L, 3)  reference MD CA trajectory
    rep_0, rep_1, ...         (optional) reference replicate CA trajectories;
                              if >=2 present, the last is held out as the eval split
                              (preferred over within-trajectory time-split)

Each model (AlphaFlow / BioEmu / MDGen / ConfRover / ProteinFlux / ...) just needs a
thin adapter that dumps its samples into this format. The benchmark core never touches
model internals -> any generator is comparable on the same footing.

Usage (cluster):
    python -m dynbench.run --input_dir <dir_of_npz> --out report.json --n_modes 10 --seed 0
"""

import os
import sys
import json
import glob
import argparse

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from dynbench.protocol import evaluate_protein, aggregate
from dynbench.leaderboard import scorecard


def _rep_key(k):                                   # sort rep_0..rep_10 numerically, not lexically
    tail = k.rsplit("_", 1)[-1]
    return int(tail) if tail.isdigit() else 0


def _load_protein(path):
    d = np.load(path, allow_pickle=True)
    name = os.path.splitext(os.path.basename(path))[0]
    model_ca = d["model_ca"]
    ref_ca = d["ref_ca"]
    reps = [d[k] for k in sorted((k for k in d.files
                                  if k.startswith("rep_") and not k.startswith("rep_bb")),
                                 key=_rep_key)]
    model_bb = d["model_bb"] if "model_bb" in d.files else None
    rep_bb = [d[k] for k in sorted((k for k in d.files if k.startswith("rep_bb_")), key=_rep_key)]
    ordered = bool(d["ordered"]) if "ordered" in d.files else True
    return name, model_ca, ref_ca, (reps or None), model_bb, (rep_bb or None), ordered


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--input_dir", required=True, help="directory of per-protein .npz files")
    p.add_argument("--out", default="dynbench_report.json")
    p.add_argument("--n_modes", type=int, default=10)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--strict", action="store_true",
                   help="exit non-zero if ANY protein produced a metric error (fail-fast for CI).")
    cli = p.parse_args()

    files = sorted(glob.glob(os.path.join(cli.input_dir, "*.npz")))
    if not files:
        raise SystemExit(f"no .npz found in {cli.input_dir}")

    per_protein, all_errors = [], []
    for f in files:
        name, model_ca, ref_ca, reps, model_bb, rep_bb, ordered = _load_protein(f)
        res = evaluate_protein(name, model_ca, ref_ca, replicates=reps,
                               n_modes=cli.n_modes, seed=cli.seed,
                               model_backbone=model_bb, replicates_backbone=rep_bb,
                               ordered=ordered)
        per_protein.append(res)
        for e in res.get("errors", []):
            all_errors.append(f"[{name}] {e}")
        # one-line per-protein peek at the headline dynamics verdict
        dyn = res["metrics"].get("timescale_logcorr", {})
        print(f"[{name}] timescale_logcorr verdict = {dyn.get('verdict', 'NA')}  "
              f"(model_closure={dyn.get('model_closure', float('nan')):.2f}, "
              f"ou_closure={dyn.get('ou_closure', float('nan')):.2f})")

    if all_errors:
        print(f"\n!! {len(all_errors)} metric error(s) surfaced (not silently dropped):")
        for e in all_errors:
            print(f"   {e}")
        if cli.strict:
            raise SystemExit(f"--strict: aborting on {len(all_errors)} metric error(s)")

    summary = aggregate(per_protein)

    print("\n==================== DYNBENCH SUMMARY (per metric) ====================")
    print(f"{'metric':22s} {'n':>3s} {'mdl_clos':>9s} {'ou_clos':>8s} "
          f"{'data-lim':>9s} {'satur':>7s} {'mdl-ok':>7s} {'mdl-fail':>9s}")
    for m, s in summary.items():
        print(f"{m:22s} {s['n']:3d} {s['mean_model_closure']:9.3f} {s['mean_ou_closure']:8.3f} "
              f"{s['frac_data_limited']:9.2f} {s['frac_saturated']:7.2f} "
              f"{s['frac_model_ok']:7.2f} {s['frac_model_fails']:9.2f}")
    print("\nReading: a metric with high frac_data_limited (low ou_closure) is NOT learnable "
          "from this data — no model can win (this is where transferable kinetics lands).")

    # Per-LAYER scorecard (the leaderboard view): L2(ensemble) vs L3(kinetics) gap is the
    # 'looks like vs is the same process' axis.
    card = scorecard(per_protein)
    pf = lambda c: ("--" if c["pass_informative"] != c["pass_informative"]
                    else f"{c['pass_informative']:.2f}")
    gap = card["like_vs_is_gap"]
    print("\n==================== LAYER SCORECARD (this model) ====================")
    print("  (pass = MODEL-OK among informative metrics; sat = saturated/uninformative fraction)")
    for L in ("L1", "L2", "L3"):
        print(f"  {L}: pass={pf(card[L]):>5s}  sat={card[L]['saturated']:.2f}")
    print(f"  L4 valid={card['L4']['valid']:.2f}   L2-L3 gap="
          f"{'nan' if gap != gap else f'{gap:+.2f}'}  (high gap = looks right, wrong dynamics)")

    with open(cli.out, "w") as f:
        json.dump({"summary": summary, "scorecard": card, "per_protein": per_protein}, f,
                  indent=2,
                  default=lambda o: None if isinstance(o, float) and not np.isfinite(o) else o)
    print(f"\nfull report -> {cli.out}")


if __name__ == "__main__":
    main()
