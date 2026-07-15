# Peer-review robustness audits (frozen v1 reports, split c42f261e)

Two reviewer-actionables answered without touching the manuscript and without cluster/cloud
(both run on the frozen local `*_report.json`). Regenerate with the scripts in this folder.

## 1. realdyn majority-threshold sweep  (`realdyn_threshold_sweep.py`)

The realdyn headline hard-codes a 0.5 majority cut (a protein "reproduces real dynamics" iff
≥50 % of its informative temporal-L3 metrics are MODEL-OK **and** L4 == VALID). Sweeping the cut:

```
model             rd_n t=0.3 t=0.4 t=0.5 t=0.6 t=0.7
classical_md        82 0.988 0.963 0.951 0.866 0.793
tica_ou             82 0.378 0.378 0.378 0.317 0.268
msm_generative      82 0.439 0.378 0.317 0.159 0.085
confrover           52 0.288 0.212 0.173 0.077 0.019
iid_equilibrium     82 0.000 0.000 0.000 0.000 0.000
bioemu               0   --    --    --    --    --     (NA-by-task: no temporal metrics)
protdyn_thermo       0   --    --    --    --    --     (NA-by-task)
```

**Verdict: threshold-robust.** Across the whole grid the oracle (classical_md) stays far above every
learned model, learned models stay above the trivial floor, and **iid_equilibrium is exactly 0.000
at every threshold** — the central "near-perfect ensemble, zero dynamics" result does not depend on
the cut. The only reordering is a mild swap of the two surrogates (msm > tica at t=0.3, tica > msm at
t≥0.5); both remain bracketed between oracle and ConfRover, so no headline claim moves.

## 2. oracle / floor robustness  (`oracle_robustness.py`)

### (A) leave-one-protein-out jackknife of realdyn — RUN
Is the bracket driven by a few proteins? Drop each protein, recompute realdyn:

```
model               n    full  jack_mean  jack_min  jack_max   swing
classical_md       82   0.951      0.951     0.951     0.963   0.012
tica_ou            82   0.378      0.378     0.370     0.383   0.012
msm_generative     82   0.317      0.317     0.309     0.321   0.012
confrover          52   0.173      0.173     0.157     0.176   0.020
iid_equilibrium    82   0.000      0.000     0.000     0.000   0.000
```

**Verdict: population property.** Every single-protein-drop swing is ≤ 0.020. The oracle holds at its
ceiling and iid holds at 0.000 under every drop — no outlier protein manufactures the separation.

### (B) leave-one-REPLICATE-out of the oracle — STAGED (data-blocked)
The true replicate-robustness check (swap which MD replicate is the held-out oracle, re-score) needs
the raw ATLAS replicate trajectories (cluster NFS, not mounted on cylab) + model submissions
(ConfRover's are stranded on the released cloud box). Procedure + exact command staged in
`oracle_robustness.py §(B)`; run once data is reachable. Requires adding
`--oracle_holdout_replicate` to `dynbench.run` (split logic in `dynbench.splits`, oracle in
`dynbench.anchors`).

---
**Still owed (manuscript edits, deferred per "先不改稿"):** Table 1 — show ensemble models' L3 cells
as NA (not a number), consistent with realdyn NA-by-task. Pure text edit, no recompute.
