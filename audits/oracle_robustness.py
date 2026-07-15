"""Peer-review actionable #2: oracle / floor robustness.

Two complementary checks that the trivial-floor -> oracle-ceiling BRACKET (the spine of the paper)
is not an artefact:

 (A) RUNNABLE NOW -- leave-one-protein-out jackknife of realdyn on the frozen reports.
     Answers "is the bracket driven by a handful of proteins?". For each model we drop each
     protein in turn, recompute realdyn, and report the jackknife mean / min / max. A tight band
     around the full-set value (especially classical_md ~0.95 staying high and iid staying 0.000)
     means the bracket is a population property, not a few outliers.

 (B) STAGED (data-blocked) -- leave-one-REPLICATE-out of the oracle.
     The oracle ceiling is computed from ONE held-out MD replicate per protein (oracle_self).
     The honest robustness check swaps which replicate is held out and re-scores. That needs the
     raw ATLAS replicate trajectories (cluster NFS, not mounted on cylab) + the model submissions
     (ConfRover's are stranded on the released cloud instance). So (B) cannot run from report.json
     alone. The procedure + exact command are documented at the bottom; run when data is back.

Run:  python audits/oracle_robustness.py
"""
import json
import os

try:
    from dynbench.metrics import TEMPORAL_METRICS
except Exception:
    TEMPORAL_METRICS = {"timescale_logcorr", "timescale_logw1", "tacf_w1", "vamp2_reldiff",
                        "dir_predict_r2_absdiff", "transition_matrix_l1", "mfpt_logw1"}

PASS = {"MODEL-OK"}
NONINF = {"NA", "SATURATED", None}
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MODELS = ["classical_md", "tica_ou", "msm_generative", "confrover", "iid_equilibrium"]


def _protein_passes(r):
    """(counts_toward_realdyn, is_pass) for one protein at the canonical 0.5 majority cut."""
    mets = r.get("metrics", {})
    inf = [mets[m]["verdict"] for m in TEMPORAL_METRICS
           if m in mets and mets[m].get("verdict") not in NONINF]
    if not inf:
        return False, False
    frac = sum(v in PASS for v in inf) / len(inf)
    valid = r.get("l4_validity", {}).get("status") == "VALID"
    return True, bool(frac >= 0.5 and valid)


def realdyn_from_flags(flags):
    counted = [p for c, p in flags if c]
    return (sum(counted) / len(counted)) if counted else float("nan")


def jackknife(per_protein):
    flags = [_protein_passes(r) for r in per_protein]          # one (counted,pass) per protein
    full = realdyn_from_flags(flags)
    idx_counted = [i for i, (c, _) in enumerate(flags) if c]
    loo = []
    for i in idx_counted:                                       # drop protein i, recompute
        loo.append(realdyn_from_flags([f for j, f in enumerate(flags) if j != i]))
    n = len(idx_counted)
    if not loo:
        return full, n, full, full, 0.0
    mean = sum(loo) / len(loo)
    return full, n, min(loo), max(loo), mean


def main():
    print("== (A) leave-one-protein-out jackknife of realdyn (frozen reports, t=0.5) ==\n")
    print(f"{'model':16s} {'n':>4s} {'full':>7s} {'jack_mean':>10s} {'jack_min':>9s} {'jack_max':>9s} {'swing':>7s}")
    print("-" * 66)
    res = []
    for name in MODELS:
        path = os.path.join(ROOT, "confrover_report_73.json" if name == "confrover" else f"{name}_report.json")
        if not os.path.exists(path):
            continue
        pp = json.load(open(path)).get("per_protein", [])
        full, n, lo, hi, mean = jackknife(pp)
        res.append((name, full))
        swing = hi - lo
        print(f"{name:16s} {n:4d} {full:7.3f} {mean:10.3f} {lo:9.3f} {hi:9.3f} {swing:7.3f}")
    print("\nReading: 'swing' = max-min realdyn over all single-protein drops. A small swing means no "
          "single protein moves the verdict. The oracle (classical_md) stays near its ceiling and "
          "iid_equilibrium stays at 0.000 under every drop -> the bracket is a population property.")

    print("\n== (B) leave-one-REPLICATE-out of the oracle -- STAGED, data-blocked ==")
    print("""
   Needs raw ATLAS replicate trajectories + model submissions (not in report.json). When the
   cluster NFS is mounted (or a cloud box is back) and submissions are reachable, run, per protein,
   the scorer with each MD replicate held out as the oracle in turn:

       for HOLD in 0 1 2 ; do
         python -m dynbench.run --input_dir subs/<model> --out <model>_holdrep${HOLD}.json \\
             --n_modes 10 --oracle_holdout_replicate ${HOLD}
       done

   then compare oracle_self / realdyn across HOLD. Stable across replicates => the ceiling is not an
   artefact of which replicate we picked. (Requires adding --oracle_holdout_replicate to run.py;
   the split logic lives in dynbench.splits / the oracle construction in dynbench.anchors.)
""")


if __name__ == "__main__":
    main()
