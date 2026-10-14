r"""Cluster self-test on REAL MD — calibrate dynbench before benchmarking models.

Loads one protein's MD trajectory (CA) from an HDF5 file and runs the three-anchor
protocol on controlled "models" whose verdicts we can interpret:

  real_replicate : an independent MD replicate of the SAME protein (if >=2 replicates).
        -> THE key test. MODEL-OK on kinetics = the metric credits reproducible real
           dynamics. DATA-LIMITED = even a true replicate can't be matched => the protein's
           kinetics is not reproducible from this trajectory length (= the negative result,
           on real data). Either outcome is informative and calibrates the thresholds.
  shuffled       : time-shuffled reference -> kinetics MUST be MODEL-FAILS (sanity).
  static         : one frame repeated      -> ensemble MUST be MODEL-FAILS (sanity).

Also prints data_diagnostics (reference ANM dir_budget): ~0 => intrinsically diffusive.

HDF5 assumptions (edit --ca_index / loader if your layout differs):
  dataset value shape (F, N, 14, 3) atom14 -> CA = [:, :, ca_index, :]   (ca_index default 1)
                  or  (F, N, 3) already-CA -> used as is.
Replicates auto-detected as keys: <key>, <key>_R1, <key>_R2, <key>_R3, <key>_0, ...

Usage (cluster, from Latent_space root):
  python -m dynbench.selftest_cluster \
      --h5 data_external/atlas_mdgen_1ns/data.h5 --key <protein_name> \
      --ca_index 1 --n_modes 10
"""

import os
import re
import sys
import argparse
from collections import Counter

import numpy as np
import h5py

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from dynbench.protocol import evaluate_protein

HEAD_B = "tacf_w1"
HEAD_A = "pdist_w1"


def _modal(verdicts):
    """Most-common verdict + stability string 'count/N' (verdict robustness over seeds)."""
    c = Counter(verdicts)
    v, n = c.most_common(1)[0]
    return v, f"{n}/{len(verdicts)}"


def _to_ca(arr, ca_index=1):
    arr = np.asarray(arr, np.float32)
    if arr.ndim == 4:               # (F, N, atoms, 3) atom14
        return arr[:, :, ca_index, :].astype(float)
    if arr.ndim == 3:               # (F, N, 3) already CA
        return arr.astype(float)
    raise ValueError(f"unexpected dataset ndim {arr.ndim}; expected 3 or 4")


def _to_bb(arr, slots):
    """Extract (F, N, 4, 3) backbone [N,CA,C,O] from atom14 via slot indices; None if not 4D."""
    arr = np.asarray(arr, np.float32)
    if arr.ndim != 4:
        return None
    return arr[:, :, slots, :].astype(float)


def _find_replicates(h5, key, ca_index, bb_slots=None):
    """Return (ca_list, bb_list_or_None) for `key` and sibling replicates that share L."""
    keys = list(h5.keys())
    cands = [key] if key in keys else []
    cands += [k for k in keys if re.fullmatch(re.escape(key) + r"[_-]?(R?\d+)", k)]
    cands = list(dict.fromkeys(cands))                  # dedupe, preserve order
    reps, bbs = [], []
    for k in cands:
        try:
            raw = h5[k][:]
            reps.append(_to_ca(raw, ca_index))
            bbs.append(_to_bb(raw, bb_slots) if bb_slots is not None else None)
        except Exception as e:
            print(f"  skip {k}: {e}")
    # keep only replicates with matching residue count
    if reps:
        L = reps[0].shape[1]
        keep = [i for i in range(len(reps)) if reps[i].shape[1] == L]
        reps = [reps[i] for i in keep]; bbs = [bbs[i] for i in keep]
    bb_list = bbs if (bb_slots is not None and bbs and all(b is not None for b in bbs)) else None
    return reps, bb_list


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--h5", required=True)
    p.add_argument("--key", required=True, help="protein key (replicates auto-detected)")
    p.add_argument("--ca_index", type=int, default=1)
    p.add_argument("--n_modes", type=int, default=10)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--repeats", type=int, default=1,
                   help="re-run with seed+i for i in [0,repeats) -> modal verdict + stability "
                        "(count/N). Use >=8 to test whether the kinetics verdict is robust or "
                        "just finite-sample noise at this trajectory length.")
    p.add_argument("--bb_slots", default=None,
                   help="comma atom14 slot indices for [N,CA,C,O] to enable the L4 rama check, "
                        "e.g. '0,1,2,4'. Verify the order for YOUR data (ATLAS != PTM). Omit -> "
                        "rama skipped (CA-only L4: clash/bond/rmsf/drift still run).")
    cli = p.parse_args()

    bb_slots = [int(x) for x in cli.bb_slots.split(",")] if cli.bb_slots else None
    if bb_slots is not None and len(bb_slots) != 4:
        raise SystemExit("--bb_slots needs exactly 4 indices: N,CA,C,O")

    with h5py.File(cli.h5, "r") as h5:
        reps, bb_reps = _find_replicates(h5, cli.key, cli.ca_index, bb_slots)
        if not reps:
            raise SystemExit(f"key '{cli.key}' not found. Available (first 10): "
                             f"{list(h5.keys())[:10]}")

    print(f"loaded {len(reps)} replicate(s); shapes {[r.shape for r in reps]}")
    rng = np.random.default_rng(cli.seed)

    # ---- assemble reference + the 'real_replicate' model ----
    if len(reps) >= 2:
        ref_ca, replicates = None, reps            # eval=reps[-1]; fit/floor=reps[:-1]
        model_real = reps[0]                       # a real replicate; it is also a floor sample
        note = (f"real_replicate=rep0; eval=rep{len(reps)-1}; floor pooled over "
                f"{len(reps)-1} replicate(s) -> a real replicate sits AT the floor")
    else:
        full = reps[0]
        cut = len(full) // 2
        ref_ca, replicates = full[cut:], None      # ref=second half (split internally)
        model_real = full[:cut]                    # model = first half
        note = "no replicates -> time-split halves"
        bb_reps = None                             # can't cleanly split backbone -> skip rama
    ref_for_eval = replicates[-1] if replicates else ref_ca

    models = {
        "real_replicate": model_real,
        "shuffled":       ref_for_eval[rng.permutation(len(ref_for_eval))],
        "static":         np.repeat(ref_for_eval[:1], len(ref_for_eval), axis=0),
    }
    model_bbs = {"real_replicate": (bb_reps[0] if bb_reps else None),
                 "shuffled": None, "static": None}
    rep_bb = bb_reps if (replicates is not None and bb_reps
                         and len(bb_reps) == len(replicates)) else None

    print(f"\nself-test ({note}; repeats={cli.repeats}; backbone={'on' if rep_bb else 'off'})\n"
          f"{'case':16s} {'kin('+HEAD_B+')':20s} {'ens('+HEAD_A+')':20s} "
          f"{'dir_r2':>7s} {'rmsf':>6s} {'L4_status':>20s} {'L4_match':>13s}")
    all_errors = set()
    for name, mdl in models.items():
        vbs, vas, dbs, rmsfs, l4s = [], [], [], [], []
        for i in range(cli.repeats):
            r = evaluate_protein(name, mdl, ref_ca, replicates=replicates,
                                 n_modes=cli.n_modes, seed=cli.seed + i,
                                 model_backbone=model_bbs[name], replicates_backbone=rep_bb)
            vbs.append(r["metrics"].get(HEAD_B, {}).get("verdict", "NA"))
            vas.append(r["metrics"].get(HEAD_A, {}).get("verdict", "NA"))
            dbs.append(r["data_diagnostics"]["anm_dir_predict_r2_ref"])
            rmsfs.append(r["data_diagnostics"]["ens_spread_rmsf_ref"])
            l4s.append((r["l4_validity"]["status"], r["l4_validity"]["match_verdict"]))
            all_errors.update(f"[{name}] {e}" for e in r.get("errors", []))
        vb, sb = _modal(vbs); va, sa = _modal(vas)
        (l4_status, l4_match), _ = _modal(l4s)
        print(f"{name:16s} {vb:13s}{sb:>6s} {va:13s}{sa:>6s} "
              f"{np.nanmean(dbs):>7.3f} {np.nanmean(rmsfs):>6.3f} {l4_status:>20s} {l4_match:>13s}")
    if all_errors:
        print(f"\n!! {len(all_errors)} metric error(s) surfaced:")
        for e in sorted(all_errors):
            print(f"   {e}")

    print("\nInterpretation:")
    print("  shuffled -> kinetics should be MODEL-FAILS; static -> ensemble MODEL-FAILS (sanity).")
    print("  real_replicate kinetics verdict is the headline:")
    print("    MODEL-OK    => metric credits reproducible real kinetics (thresholds sane).")
    print("    DATA-LIMITED=> even a true replicate isn't matchable => kinetics not reproducible")
    print("                   from this trajectory length (= the negative result, on real data).")
    print("  If sanity checks misfire, tune sat_tol/learn_tol in protocol.verdict_for_metric.")


if __name__ == "__main__":
    main()
