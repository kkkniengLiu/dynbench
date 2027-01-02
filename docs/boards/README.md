[← DynBench](../../README.md)  ·  [Methods](README.md#methods)  ·  **English** / [中文](README.zh-CN.md)  ·  [Open interactive leaderboards ↗](https://kkkniengliu.github.io/dynbench/?lang=en#coverage)

# DynBench · Protein properties

**Snapshot · 2027-01-02 · Some configurations have partial coverage**

Each board addresses a different property of generated proteins. Scores describe agreement with finite reference simulations. No overall winner is assigned.

[Specialist and partial scores](Results.md) · [CSV](data/rankings.csv)

The September 2026 [bioRxiv](https://doi.org/10.64898/2026.09.02.748111) preprint studied how to distinguish ensemble agreement from temporal fidelity. Shuffling MD frames preserves order-independent properties by construction. It provides a control for tests of time ordering. This update adds model evaluations, including aSAM and STARLING 2, and independent tests of contact persistence. The newer results are reported here separately from the preprint.

Of 40 configurations, 25 cover all 118 proteins on the 50-frame structure and ensemble boards. Of those, 8 qualify for both temporal rankings. Three have partial coverage and 12 use native budgets. Each specialist task has its own reference set.

| Level | Property | Question | Sort by ↓ | Lowest on 118 | Estimate |
|:---|:---|:---|:---|:---|:---|
| [L1](L1.md) | Fold proximity | How close are sampled backbones to conformations in the reference simulation? | Nearest Cα RMSD (Å) | ESMFlow + template distilled | 1.180 |
| [L2](L2.md) | Residue flexibility | Which parts of the protein fluctuate, and by how much? | RMSF MAE (Å) | AlphaFlow + template base | 0.288 |
| [L3](L3.md) | Motion memory | How quickly do internal motions lose correlation? | ACF discrepancy | BioEmu-2 | 0.11545 |
| [L4](L4.md) | Contact persistence | Will a residue pair stay in its current contact state over the next 2–20 ns? | Persistence ΔBrier | BioEmu-2 | 0.03847 |

PVB and UniSim have 57 exact ATLAS chain identifiers and two further PDB matches in their training lists. The AlphaFlow / ESMFlow panel includes one ATLAS chain identical in sequence to a training entry. Other pretraining overlap can remain. Retrospective36 was examined earlier. Treat all rankings as descriptive, with different initial information, input requirements and training exposure.

## Configuration coverage

A dash means outside the current panel. Zero denotes no verified score yet. Missing outcomes never count as failed biological predictions. Protein identity, time grid and observation budget must agree before extending coverage. A configuration can have multiple tasks, counted separately.

| Configuration | ATLAS /82 | Retro /36 | Total /118 | Eligible evidence | Notes |
|:---|:---|:---|:---|:---|:---|
| MDGen | 82 | 36 | 118 | L1–L4 |  |
| ProAR | 82 | 36 | 118 | L1–L4 |  |
| BioEmu-2 | 82 | 36 | 118 | L1–L4 |  |
| PVB | 82 | 36 | 118 | L1–L4 | ATLAS overlap |
| UniSim | 81 | 35 | 116 | L1–L4 | ATLAS overlap |
| ConfRover · ordered | 73 | 36 | 109 | L1–L4 |  |
| PLaTITO-3M · LN64 | 82 | 36 | 118 | L1–L4 | LN64 variant |
| LQ-Molecule · neural 1 ns | 82 | 36 | 118 | L1–L4 | Neural only |
| LQ-Molecule · neural 2 ns | 82 | 36 | 118 | L1–L4 | Neural only |
| BioKinema · sqrt 1 ns | 82 | 36 | 118 | L1–L4 | 1 ns output |
| AlphaFlow 12L + template base | 82 | 36 | 118 | L1–L2 | Archived ATLAS samples |
| AlphaFlow 12L + template distilled | 82 | 36 | 118 | L1–L2 | Archived ATLAS samples |
| AlphaFlow base | 82 | 36 | 118 | L1–L2 | Archived ATLAS samples |
| AlphaFlow distilled | 82 | 36 | 118 | L1–L2 | Archived ATLAS samples |
| AlphaFlow + template base | 82 | 36 | 118 | L1–L2 | Archived ATLAS samples |
| AlphaFlow + template distilled | 82 | 36 | 118 | L1–L2 | Archived ATLAS samples |
| ESMFlow base | 82 | 36 | 118 | L1–L2 | Archived ATLAS samples |
| ESMFlow distilled | 82 | 36 | 118 | L1–L2 | Archived ATLAS samples |
| ESMFlow + template base | 82 | 36 | 118 | L1–L2 | Archived ATLAS samples |
| ESMFlow + template distilled | 82 | 36 | 118 | L1–L2 | Archived ATLAS samples |
| IDPFold2 | 82 | 36 | 118 | L1–L2 | Training pool overlap · sequence only |
| trFlow | 82 | 36 | 118 | L1–L2 | R1 input |
| aSAMc | 82 | 36 | 118 | L1–L2 | R1 input |
| aSAMt · 300 K | 82 | 36 | 118 | L1–L2 | Temperature extrapolation · R1 input |
| OriDynamics | 82 | 36 | 118 | L1–L2 |  |
| ConfDiff-MD | 44 | 32 | 76 | L1–L2 | [Subset scores](Results.md#partial) |
| DynaProt · M + J | 82 | 36 | 118 | L1–L2 | Gaussian samples |
| Boltz-2 · MD | 82 | 36 | 118 | L1–L2 | Ensemble |
| BBFlow | 82 | — | — | L1 geometry, L2 | Native budget |
| EBA | 82 | — | — | L1 geometry, L2 | Native budget |
| SimpleFold | 82 | — | — | L1 geometry, L2 | Native budget |
| ConfRover · unordered | 82 | — | — | L1 geometry, L2 | Native budget |
| BioEmu · non-recursive | 82 | — | — | L1 geometry, L2 | Native budget |
| ProTDyn · dynamics | 82 | — | — | L1 geometry, L2 | Native budget |
| ProTDyn · thermo | 82 | — | — | L1 geometry, L2 | Native budget |
| Str2Str | 82 | — | — | L1 geometry, L2 | Native budget |
| MarS-FM | 80 | — | — | L1 geometry, L2 | Native budget |
| BioKinema · full | 80 | — | — | L1 geometry, L2 | Native budget |
| BioKinema · intended MSA | 80 | — | — | L1 geometry, L2 | Native budget |
| P2DFlow | 81 | — | — | L1 geometry, L2 | Native budget |

## Native budgets

| Configuration | ATLAS | Draws | Spacing outliers | RMSF MAE (Å) | Contact JSD |
|:---|:---|:---|:---|:---|:---|
| BBFlow | 82/82 | 250 | 0.000% | 0.506 | 0.001358 |
| EBA | 82/82 | 250 | 0.054% | 0.806 | 0.001272 |
| SimpleFold | 82/82 | 250 | 0.000% | 1.165 | 0.004203 |
| ConfRover · unordered | 82/82 | 250 | 9.401% | 1.178 | 0.001926 |
| BioEmu · non-recursive | 82/82 | 10–247 | 0.011% | 1.469 | 0.001891 |
| ProTDyn · dynamics | 82/82 | 10 or 30 | 5.940% | 12.250 | 0.015201 |
| ProTDyn · thermo | 82/82 | 250 | 6.660% | 12.877 | 0.013998 |
| Str2Str | 82/82 | 100 | 0.000% | 5.786 | 0.008233 |
| MarS-FM | 80/82 | 100 | 46.538% | 64.045 | 0.021444 |
| BioKinema · full | 80/82 | 101 | 0.008% | 0.762 | 0.002571 |
| BioKinema · intended MSA | 80/82 | 101 | 0.008% | 0.438 | 0.001588 |
| P2DFlow | 81/82 | 56 or 250 | 0.000% | 0.637 | 0.001287 |

## Other tasks

| Separate evaluations | Models | Coverage |
| :--- | ---: | ---: |
| [IDP dimensions](Results.md#idp) | STARLING 2 · IDPFold2 · IDPForge | 42 experimental Rg values |
| [Distance maps](Results.md#macdiff) | Mac-Diff 128 / 256 | 35/35 and 14/44 chains |
| [Trajectory transfer](Results.md#transfer) | ATMOS · TEMPO | 118 proteins |
| [Native dynamics](Results.md#mdcath) | ATMOS · TEMPO | 62 mdCATH domains |
| [Sampling protocol](Results.md#cli100) | DynaFold ES / FS · ProDy ANM | 118 proteins |
| [Partial scores](Results.md#partial) | ConfDiff-MD · UniSim · ConfRover | 76, 116 and 109 of 118 |
| [Native budgets](Results.md#native) | 12 configurations incl. P2DFlow | 80–82 ATLAS proteins |

## Methods

All four rankings are independent. A model can qualify for L4 even if its L1 or L3 score is poor. Ordered and unordered outputs have separate eligibility. An inapplicable layer carries no score or rank.

Every ranked configuration contributes 50 Cα frames per chain. L3 and L4 additionally require a physical grid from 0 to 98 ns in 2 ns increments. The 1 ns and 2 ns labels refer to the output interval. Both temporal boards use a 2 ns sampling grid. Archived AlphaFlow and ESMFlow ensembles use 50 evenly indexed draws out of 250 on ATLAS. Model settings remain separate. Native budgets and specialist tasks are listed separately.

Independent replicas rotate through selection, fitting and evaluation. Three roles have equal weight per chain. L1–L3 report the median across chains. L4 averages each loss difference over 40 starting points, three roles and four horizons within a chain, then takes the mean over chains. A contact requires Cα separation below 8 Å. The same held-out events are used for model and MD. Positive ΔBrier favours MD.

Each board requires complete records for its exact cohort. Combined118 weights each chain once. Intervals are descriptive 95% percentile intervals over 10,000 resamples of whole chains within cohorts. No multiplicity correction, rank significance or seed uncertainty is implied. Equal displayed point estimates share a rank.

Outliers refer to adjacent Cα distances outside 3.0–4.5 Å. A clash requires Cα separation below 4 Å and a sequence separation greater than two residues. L1 proximity rewards closeness to the reference and can also reward a rigid near-start trajectory. L2 and L3 test other properties. Endpoint agreement permits a break followed by return. The L4 score targets uninterrupted persistence, without ranking return probabilities independently.

PVB and UniSim have 57 exact ATLAS chain identifiers and two further PDB matches in their training lists. The AlphaFlow / ESMFlow panel includes one ATLAS chain identical in sequence to a training entry. Other pretraining overlap can remain. Retrospective36 was examined earlier. Treat all rankings as descriptive, with different initial information, input requirements and training exposure.

DynaProt M + J draws 50 Gaussian samples around the first structure of replica 1. One ATLAS sequence matches a training sequence. The Boltz-2 MD configuration is treated as an ensemble.
