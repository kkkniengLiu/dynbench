# BioKinema preliminary scout — evidence note (2026-07-10)

**Purpose.** Corroborate that the *physically-valid-but-kinetically-limited* ordered mode
(observed for ConfRover on the frozen leaderboard) is not unique to ConfRover, using a
concurrent all-atom ordered generator, **BioKinema** (IDEA-XL/BioKinema; HF `fengb/BioKinema`;
bioRxiv 2026.02; all-atom diffusion with hierarchical coarse-forecasting + fine-interpolation
explicitly designed to resist autoregressive blow-up).

**This is a preliminary scout, NOT a frozen-leaderboard row.** It is deliberately outside the
official split reporting and is disclosed as such.

## Method
- **Fair checkpoint:** `BioKinema_CATH+octapeptide_beta0.25.pt` (long-time single-chain protein
  model, trained on CATH + octapeptides — **NOT** the `sqrt` checkpoint, which is trained on
  Atlas and would leak). Only the non-Atlas checkpoint is used.
- **Zero-shot ATLAS:** start from each target's MD frame-0 (from BioKinema's own shipped
  `atlas_benchmark/init_frames`), roll out a 101-frame trajectory (beta=0.25, N_sample=5).
- **Single-sequence mode:** MSA disabled (`--data.msa.enable false`; N_msa=1). BioKinema's
  intended mode uses MSA; MSA integration in protenix did not activate via the config switch
  (silent single-seq fallback) and was deferred. Single-sequence is therefore a *lower bound*
  on the model's fidelity — a caveat to state.
- **Scoring:** sample-0 CA trajectory → dynbench submission (ordered=True) → `dynbench.run`;
  reference replicates from the same ATLAS data.h5 as the leaderboard.
- **Subset:** 6 proteins spanning 39–554 residues (7lp1_A 39, 7n0j_E 101, 7la6_A 221,
  7qsu_A 374, 7p41_D 448, 7mf4_A 554).

## Result (6-protein subset, single-sequence)
| layer | value |
|---|---|
| L2 ensemble (informative-pass) | 0.63 |
| L3 kinetics (informative-pass) | 0.15 |
| L4 valid | 0.83 (5/6) |
| **realdyn (L4-gated kinetics)** | **0.00** |
| L2–L3 gap | +0.48 |
| geometric blow-up | **0 / 6** (Rg_max/frame-0 ≤ 1.24 on all, incl. 554-res) |

Per-protein L4: 5 VALID, 1 INVALID_GEOMETRY (7la6_A, via clash_frac 0.75 vs reference envelope
[0.34, 0.49]). Virtual Cα–Cα median 3.76–3.84 Å (frac in-band 1.00) on every target.

## Interpretation
- **Physically valid, does not blow up** — unlike MDGen (12/82 valid) and MarS-FM (0/82),
  including at 554 residues. BioKinema's anti-blow-up architecture holds.
- **Yet realdyn 0** on this subset — reproduces essentially no transferable kinetics, the same
  clean-but-kinetically-limited mode as ConfRover, on a third (all-atom diffusion) architecture.
- **Bottom line:** the clean-ordered mode is not a ConfRover artefact. This is corroborating,
  preliminary evidence, not a leaderboard verdict.

## Caveats (state in text)
- n = 6 (not the frozen 82); single-sequence (BioKinema's intended MSA mode deferred, may
  understate kinetics); sample-0 trajectory only. Not content-addressed into a frozen release.

## Reproduce
cylab `~/BioKinema` (env `biokinema`), `~/bk_run_scout.sh` / `~/bk_scout5_qc.sh` /
`~/bk_build_score.sh` / `~/bk_realdyn.sh`; report `~/bk_scout_report.json`.
