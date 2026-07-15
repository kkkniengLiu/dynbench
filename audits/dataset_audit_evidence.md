# Dataset-audit evidence (frozen, auditable)

Scope: evidence files behind the small-peptide dataset audit + the MDGen ordered-model row.
Claims here are deliberately narrow (see "Claim discipline"). Every number traces to a committed
JSON; re-derivable from the listed inputs.

## Claim discipline (what we DO and do NOT say)

- **MDGen**: we do **not** say "MDGen cannot learn dynamics". We say: *in our ATLAS full-protein
  setting, MDGen-generated samples show frequent geometric invalidity, so its ordered-dynamics
  score is gated by the L4 physical-validity layer.* No extrapolation to MDGen's native peptide task.
- **Timewarp AD (alanine dipeptide)**: a **positive control**, not a protein conclusion. It shows
  dynbench's replicate-calibrated oracle recovers real kinetic signal in a low-complexity system
  (so the benchmark is not trivially zeroing all kinetics).
- **Complexity spectrum**, not strong causation: low-complexity peptides are learnable; full
  proteins are much harder. Low protein oracle scores may arise jointly from conformational
  complexity, sampling length, observable choice, and replicate quality — not a single cause.
- **Timewarp 4AA stride-100 (0.13)** is a **discarded sensitivity check** (1 ns/frame washes out
  fast peptide kinetics). Only stride-10 (or finer) results may be cited.
- **mdCATH / PTM** are **external-protein oracle ladders (baselines only), not model boards**. They
  test that the floor→oracle dissociation generalises off ATLAS. Deep-model cross-database inference
  is deferred (avoids confounding failure with training-domain shift). The deep-model board stays on
  ATLAS.

## 1. MDGen geometry (L4 GEOMETRY_INVALID) — genuine, not an adapter bug

Evidence: [`audits/mdgen_geometry_qc.json`](mdgen_geometry_qc.json) (per-protein) + QC card
`qc/mdgen_qc.json` + report `mdgen_report.json`. Submissions: cloud `submissions/mdgen/*.npz`
(82 proteins, ordered trajectory, 2000 frames after stride-5 of the native 10000-frame
autoregressive MDGen rollout).

| quantity | value |
|---|---|
| invalid proteins (>50% frames with an adjacent CA break/clash) | **69 / 82 = 84.1%** |
| L4_valid (report) | 0.146 |
| **adapter sanity: median adjacent CA-CA across proteins** | **3.85 Å** (ideal 3.8 → extraction OK) |
| thresholds | clash <3.0 Å, break >4.5 Å |

Worst offenders (protein | L | bond_min Å | bond_max Å | %frames invalid):
6h49_A 157 0.75 44.2 98% · 6tly_A 99 0.51 77.0 97% · 7bwf_B 92 0.84 87.8 96% ·
7lao_A 271 1.28 35.1 95% · 6l8s_A 650 0.72 27.3 95%.

Reading: median bond 3.85 Å proves CA selection + nm→Å units are correct (the failure is **not**
conversion). bond_min ~0.5 Å (atomic overlap) and bond_max up to ~88 Å (chain rupture) are genuine
MDGen output pathologies. → MDGen is a 2nd ordered deep model whose kinetics is **gated by L4**,
demonstrating L4 is load-bearing, not decorative.

## 2. Timewarp alanine dipeptide — positive control

Evidence: [`audits/timewarp_ad_manifest.json`](timewarp_ad_manifest.json) (source, sha256, stride,
observable, oracle/iid definitions) + `bench_out_timewarp_ad/leaderboard.json`.

- Source: `microsoft/timewarp` (HF) subset `AD-3`, via hf-mirror.com. ad1 (train) + ad2 (test) =
  two **independent** long trajectories (native 0.25 ps dt, 800k frames; stride 100 → ~8k frames).
- Observable: all heavy-atom pairwise distances (CA degenerate for a 2-residue peptide); identical
  TICA/timescale machine as the protein scoring.
- Oracle: cross-replicate (ad1 vs ad2). iid floor: dynbench `iid_equilibrium`.

| baseline | realdyn (L4-gated kinetics) | L3 |
|---|---|---|
| classical_md (oracle) | **1.00** | 0.71 |
| iid_equilibrium (floor) | **0.00** | 0.00 |

Reading: in a low-complexity, well-sampled system the oracle cleanly separates from the iid floor —
the benchmark identifies real kinetic signal when it exists.

### 2b. ITO / MDshare alanine dipeptide — independent robustness check

Evidence: [`audits/ito_mdshare_ad_manifest.json`](ito_mdshare_ad_manifest.json) +
`bench_out_ito_ad/leaderboard.json`. A **different** alanine-dipeptide simulation (MDshare
`alanine-dipeptide-3x250ns`, the public training data behind ITO / PyEMMA / deeptime dynamics
claims), **three independent** 250 ns replicates (stronger than Timewarp's 2), different lineage.
sha256 recorded. stride 50 → ~5000 frames/rep; heavy-atom pairwise-distance observable.

| baseline | realdyn | L3 |
|---|---|---|
| classical_md (oracle) | **1.00** | 1.00 |
| msm_generative | **1.00** | 1.00 |
| tica_ou | **1.00** | 0.83 |
| iid_equilibrium (floor) | **0.00** | 0.00 |

Reading: with 3 independent well-sampled replicates, **not only the oracle but the MSM and OU
generative baselines reach realdyn 1.00**, while the trivial iid floor stays 0. Two independent AD
datasets (Timewarp + MDshare) agree → the low-complexity "kinetics is learnable" anchor is not an
artifact of one simulation, and the benchmark rewards genuine kinetic learning when the data
supports it.

## 3. Timewarp 4AA tetrapeptides

- **stride-100 (DISCARDED):** oracle realdyn 0.13, iid 0.00 — native dt 1 ps × stride 100 = 1 ns/frame
  washes out fast peptide kinetics; time-split (correlated) pseudo-replicate oracle. Sensitivity
  check only; not citable.
- **stride-10 (in progress):** 10 ps/frame, ~2500 frames/half. Result + manifest to be appended.
  If the oracle recovers well above iid → statistical reinforcement of the positive control; if it
  stays low → an intermediate complexity point (4 residues already harder than 2). Either is reported.

_Last updated mid-run; section 3 stride-10 row pending._

## 4. External-protein generality — mdCATH-82 and PTM-85

Evidence: [`audits/mdcath_manifest.json`](mdcath_manifest.json) + [`audits/ptm_manifest.json`](ptm_manifest.json)
(each embeds the full board + content hash). Baseline ladder only (oracle / MSM / OU / iid); no deep
model scored. Same five-layer protein pipeline, anchors and verdict as ATLAS.

| dataset | iid L2 (ensemble) | iid L3 (kinetics) | oracle L3 | oracle L4-valid |
|---|---|---|---|---|
| ATLAS-82 | ~1.0 | **0.00** | 0.95 (realdyn) | 1.00 |
| mdCATH-82 (320 K, stride 4) | 0.99 | **0.00** | 0.85 | 1.00 |
| PTM-85 (phospho, 3 replicates) | 1.00 | **0.00** | 0.87 | 1.00 |

Reading: the same signature — i.i.d. floor near-perfect on the ensemble (L2 ≈ 1.0) and exactly zero
on kinetics (L3 = 0.00), oracle recovering kinetics — reproduces on three independent protein
datasets. The dissociation is not ATLAS-specific. PTM additionally is a positive control (chemical
modification; the replicate oracle recovers a learnable signal). Role: generality check, not another
model board; cross-database deep-model inference deferred.

### 4b. mdCATH temperature invariance (robustness note, NOT a new axis)

mdCATH provides five temperatures per domain (320/348/379/413/450 K). Running the baseline ladder at
all five (82 domains each) gives a **flat** result — the dissociation is temperature-invariant:

| T (K) | oracle L3 | tica_ou L3 | msm L3 | iid L3 |
|---|---|---|---|---|
| 320 | 0.850 | 0.729 | 0.355 | 0.000 |
| 348 | 0.837 | 0.740 | 0.357 | 0.000 |
| 379 | 0.840 | 0.696 | 0.357 | 0.000 |
| 413 | 0.845 | 0.709 | 0.409 | 0.000 |
| 450 | 0.857 | 0.684 | 0.316 | 0.000 |

The oracle holds at 0.84–0.86 and the trivial floor is 0.00 at every temperature; the surrogate
baselines wander non-monotonically within noise (msm peaks at 413 K), so there is **no temperature
trend**. This is reported as a one-line robustness statement (the dissociation is not a low- or
high-temperature artefact), **not** as a temperature axis or a five-row main-text table — presenting
it as a trend would be padding. Boards: `bench_mdcath_T{320,348,379,413,450}/mdcath_board.json`.
