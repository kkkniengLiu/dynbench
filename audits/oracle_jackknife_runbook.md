# Runbook — leave-one-replicate-out oracle-ceiling audit

Addresses the reviewer concern that the oracle ceiling (realdyn ~0.95) may depend on *which*
MD replicate was held out. The audit re-scores every ATLAS-82 protein with each replicate held
out as the eval target in turn and reports the `classical_md` realdyn swing.

## RESULT — RUN 2026-07-10 on full ATLAS-82 (cloud, myconda) ✅
`classical_md` oracle realdyn by hold-out = **0.976 / 0.976 / 0.951** → **swing 0.024**
(mean 0.968, range 0.951–0.976); `iid_equilibrium` = **0.000 at every hold-out**; reference
replicate Layer-4 valid 82/82 in all three configs. The headline 0.95 = the lowest hold-out
(conservative end). PASS. Artifact: `audits/oracle_replicate_jackknife.json`. Manuscript
Methods (Uncertainty section) + Discussion §77 updated with these numbers.

**Pass criterion:** `classical_md` realdyn swing small (target <= ~0.03) AND `iid_equilibrium`
== 0.00 at every hold-out. Met (swing 0.024). Also verified end-to-end on synthetic replicates
(`python -m dynbench.oracle_replicate_jackknife --selftest` -> `ORACLE_JACKKNIFE_OK`).

## Note on cost / mode
Default is **anchors-only** (scores only classical_md + iid_equilibrium per fold; skips the
expensive msm/tica_ou generators) — this is all the ceiling audit needs. The full-82 x 3-fold
run took ~1.5 h on the cloud 4090 node (the 493–725-residue giants dominate; CPU-only). Pass
`--full_ladder` to score the whole baseline ladder each fold. Run under `python -u` so progress
(`[i/82] scored ...`) is unbuffered and a mid-run interruption does not lose the log.

## Where `data.h5` lives
- **Cloud matpool 4090** (paramiko `scratchpad/cf_ssh.py`, password rotates per rental):
  `/teams/ChiLab_A2_1742531313/Kaining_Liu/Latent_space/data_external/atlas_mdgen_1ns/data.h5`
  conda env with h5py = `myconda`; run from the `Latent_space` dir so `dynbench` imports.
- **cylab**: only once `data.h5` is rsynced there (still pending per the CLAUDE.md to-do).

## Cloud run (one shot)
```bash
# on the cloud node, from the repo root that contains data.h5
cd /teams/ChiLab_A2_1742531313/Kaining_Liu/Latent_space
source activate myconda      # env that has numpy/scipy/h5py/mdtraj + dynbench importable
python -m dynbench.oracle_replicate_jackknife \
    --h5 data_external/atlas_mdgen_1ns/data.h5 \
    --keys_file figure1_frozen_v3/official_split.json \
    --n_modes 10 --seed 0 \
    --out audits/oracle_replicate_jackknife.json
```
The `--keys_file` loader accepts either the ATLAS keys CSV (a `name` column) or the frozen
`official_split.json` (list/dict of base keys); use the frozen split so the audit runs on
exactly the 82 leaderboard proteins.

## Expected console tail
```
==== oracle-ceiling stability (leave-one-replicate-out) ====
  classical_md     realdyn 0.9xx-0.9xx (swing 0.0xx, mean 0.9xx)
  iid_equilibrium  realdyn 0.000-0.000 (swing 0.000, mean 0.000)
```

## After the run
1. Pull `audits/oracle_replicate_jackknife.json` back to the laptop
   (`scratchpad/cf_get.py` / scp).
2. Read `summary.classical_md.realdyn_swing`. If <= ~0.03 and the floor is 0.00 everywhere,
   the ceiling is replicate-robust: replace the manuscript's "not yet run on the full
   82-protein set" flag (Methods, Uncertainty section) with the measured swing, and add the
   json to the frozen bundle + manifest (bump the leaderboard version).
3. If the swing is large, that is itself a finding — report it and re-examine the single-
   replicate oracle definition.

## Notes
- ATLAS proteins ship with R replicates each (typically 3) => R hold-out folds per protein;
  proteins with a single replicate are skipped (the audit needs >= 2).
- Deterministic: fixed `--seed`, replicate order otherwise preserved. Re-runs reproduce.
- CPU-only; the full 82-protein x R-fold sweep is minutes-scale, no GPU.
