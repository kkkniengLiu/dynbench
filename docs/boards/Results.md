[← DynBench](../../README.md) · [中文](Results.zh-CN.md) · [Interactive tables](https://kkkniengliu.github.io/dynbench/?lang=en#coverage)

# DynBench · Specialist and partial results · 2027-01-02

The September 2026 [bioRxiv](https://doi.org/10.64898/2026.09.02.748111) preprint studied how to distinguish ensemble agreement from temporal fidelity. Shuffling MD frames preserves order-independent properties by construction. It provides a control for tests of time ordering. This update adds model evaluations, including aSAM and STARLING 2, and independent tests of contact persistence. The newer results are reported here separately from the preprint.

Of 40 configurations, 25 cover all 118 proteins on the 50-frame structure and ensemble boards. Of those, 8 qualify for both temporal rankings. Three have partial coverage and 12 use native budgets. Each specialist task has its own reference set.

[IDP · Radius of gyration](#idp) · [Mac-Diff · Distance maps](#macdiff) · [ATMOS & TEMPO · Transfer](#transfer) · [mdCATH · 62 domains](#mdcath) · [Forecast horizons](#horizons) · [DynaFold · 100 steps](#cli100) · [ProDy ANM · Control](#control) · [Partial cohorts](#partial) · [Native budgets · ATLAS](#native) · [Ordered trajectories](#ordered) · [Ensemble sampling](#ensemble)

<a id="idp"></a>

## IDP · Radius of gyration

42 disordered sequences (24–334 residues) with experimental Rg. For each sequence we compare the root mean square of 50 equal-weight Cα radii with experiment, then average the absolute errors across sequences. STARLING 2 uses Cα distance maps directly, with the recorded ionic strengths and 30 DDIM steps. IDPFold2 uses sequence input and IDPForge uses a secondary-structure library without relaxation. The Cα approximation omits full scattering physics. Conditioning differs and training overlap remains possible. These ensemble samples carry no time axis.

**STARLING v2.0.0 ViT weights · idptools/starling@b1c853f8 · 50 samples per sequence**

| Configuration | Scored | Representation | MAE (nm) | Median abs. error (nm) |
| :--- | ---: | ---: | ---: | ---: |
| IDPFold2 | 42/42 | Cα coordinates | 0.5830 | 0.4996 |
| IDPForge | 42/42 | Cα coordinates | 1.0518 | 0.7185 |
| STARLING 2 | 42/42 | Cα maps | 0.2485 | 0.1670 |

[Experimental Rg source](https://github.com/KULL-Centre/papers/blob/85979b1b4123b6b5391b617d16551969eda9f56e/2021/CG-IDPs-Tesei-et-al/optimization/code/analyse.py) · [STARLING](https://github.com/idptools/starling/tree/b1c853f8)

<a id="macdiff"></a>

## Mac-Diff · Distance maps

50 raw maps per chain, compared with pseudo-Cβ distances from MD. We symmetrize off-diagonal pairs and cap distances at 20 Å for Wasserstein-1 (Å). Contact JSD uses <8 Å (nats). We average over three reference comparisons per chain and report medians across the scored chains. MD columns compare replicas on those same chains. Asymmetry is the mean absolute difference between opposite entries before symmetrization (Å). No 3D reconstruction. Six tensors were missing in a zero-output residual branch of the 256 checkpoint. Its incomplete subset is exploratory. A dash marks unavailable scores.

| Configuration | Cohort | Residues | Scored | W₁ (Å) | MD W₁ (Å) | JSD | MD JSD | Asym. (Å) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Mac-Diff-128 | ATLAS | 40–128 | 26/26 | 1.5425 | 0.3429 | 0.013261 | 0.002798 | 0.7289 |
| Mac-Diff-128 | Retro | 40–128 | 9/9 | 0.8440 | 0.2095 | 0.009646 | 0.001438 | 0.5000 |
| Mac-Diff-256 | ATLAS | 129–256 | 0/22 | — | — | — | — | — |
| Mac-Diff-256 | Retro | 129–256 | 14/22 | 1.0623 | 0.2083 | 0.011352 | 0.001466 | 0.3041 |

<a id="transfer"></a>

## ATMOS & TEMPO · Transfer

Both models use mdCATH 320 K weights. ATMOS starts with replica 1 and an offline MSA. Its 50-frame window includes the start (0–98 ns). TEMPO takes two frames at 0 and 1 ns, then we score 2–100 ns. The MD window is 0–98 ns. The input replica also enters the three rotating roles. One ATLAS sequence matches the pooled ATMOS training/validation list and TEMPO training list. See the sensitivity check below. Scores are descriptive across these different starting conditions.

**Four horizons · L4 relative to MD · median Cα spacing outlier rate**

| Configuration | Cohort | Scored | L1 (Å) | L2 (Å) | L3 | L4 ΔBrier | JSD | Spacing |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| ATMOS | Combined | 118 | 1.655 | 0.443 | 0.14019 | +0.07155 | 0.001531 | 0.00% |
| ATMOS | ATLAS | 82 | 2.041 | 0.539 | 0.14378 | +0.06894 | 0.001482 | 0.00% |
| ATMOS | Retro | 36 | 1.222 | 0.270 | 0.12669 | +0.07749 | 0.001679 | 0.00% |
| TEMPO | Combined | 118 | 1.572 | 0.515 | 0.16632 | +0.11439 | 0.003024 | 4.17% |
| TEMPO | ATLAS | 82 | 1.958 | 0.692 | 0.18036 | +0.11606 | 0.003105 | 4.62% |
| TEMPO | Retro | 36 | 1.277 | 0.336 | 0.12682 | +0.11057 | 0.002865 | 3.46% |

**Proteins with lower persistence loss in time order than after shuffling. Reversal counts the same protein winning at 2 ns and losing at 20 ns.**

| Configuration | Cohort | 2 ns | 4 ns | 10 ns | 20 ns | Reversal |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| ATMOS | Combined | 113 | 100 | 37 | 22 | 91/118 |
| ATMOS | ATLAS | 81 | 71 | 31 | 17 | 64/82 |
| ATMOS | Retro | 32 | 29 | 6 | 5 | 27/36 |
| TEMPO | Combined | 115 | 66 | 25 | 10 | 105/118 |
| TEMPO | ATLAS | 81 | 46 | 21 | 10 | 71/82 |
| TEMPO | Retro | 34 | 20 | 4 | 0 | 34/36 |

**20 ns · Model minus held-out MD (percentage points). Positive stay and negative return count as opposed. Cancellation also requires the absolute net bias to be smaller than both absolute components.**

| Configuration | Cohort | Support | Stay (pp) | Return (pp) | Net (pp) | Opposed | Cancellation |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| ATMOS | Combined | 71.18% | +20.85 | -12.70 | +8.15 | 114 | 96/118 |
| ATMOS | ATLAS | 71.43% | +19.58 | -11.96 | +7.62 | 78 | 66/82 |
| ATMOS | Retro | 70.62% | +23.76 | -14.39 | +9.36 | 36 | 30/36 |
| TEMPO | Combined | 66.71% | +34.75 | -21.99 | +12.77 | 116 | 108/118 |
| TEMPO | ATLAS | 65.77% | +35.21 | -22.04 | +13.16 | 80 | 72/82 |
| TEMPO | Retro | 68.86% | +33.71 | -21.85 | +11.86 | 36 | 36/36 |

**Sensitivity · Use replica 1 only for task selection, with separate fitting and test replicas.**

| Configuration | n | L4 ΔBrier | Reversal | Cancellation |
| :--- | ---: | ---: | ---: | ---: |
| ATMOS | 118 | +0.07470 | 88 | 86 |
| TEMPO | 118 | +0.11726 | 99 | 109 |

<a id="mdcath"></a>

## mdCATH · 62 domains

62 of 64 domains had compatible topologies. 320 K, one trajectory per domain and model. Score 398 frames at 1 ns spacing (2–399 ns). The three reference roles exclude the input replica. At 20 ns we measure whether aligned adjacent-frame Cα RMSD increases at 20 ns boundaries. Divide the mean step into 20, 40, …, 380 ns by the mean of all other steps, then divide by the corresponding MD ratio. The across-domain median describes a boundary association. The interval is a 95% domain bootstrap interval.

**20 ns · ΔBrier relative to MD · median Cα spacing outlier rate**

| Configuration | n | Spacing | Boundary / MD | 95% interval | Stay ΔBrier | End ΔBrier |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| ATMOS | 62 | 0.00% | 1.23 | 1.18 – 1.25 | +0.05204 | +0.02446 |
| TEMPO | 62 | 28.03% | 1.78 | 1.74 – 1.85 | +0.10924 | +0.04754 |

<a id="horizons"></a>

## Forecast horizons

Δ is persistence Brier loss minus the indicated control (MD or 20 permutations), averaged over roles and proteins using all eligible events. Negative values favour the model. For probability biases we require ≥10 observations per contact and initial state in fitted MD and each relevant model. Both models share support on mdCATH. Transfer support is model-specific. Stay plus return equals net bias before rounding. The single-seed estimates are descriptive.

**mdCATH · 62 domains · 1 ns spacing**

| Configuration | ns | Δ MD | Δ shuffle | Wins | Support | Stay (pp) | Return (pp) | Net (pp) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| ATMOS | 2 | +0.02670 | -0.06414 | 62/62 | 89.28% | +3.18 | -2.35 | +0.83 |
| ATMOS | 4 | +0.03646 | -0.06086 | 59/62 | 89.28% | +6.29 | -5.42 | +0.87 |
| ATMOS | 10 | +0.04892 | -0.04465 | 52/62 | 89.28% | +8.91 | -8.84 | +0.07 |
| ATMOS | 20 | +0.05204 | -0.02993 | 42/62 | 89.28% | +8.80 | -9.40 | -0.61 |
| TEMPO | 2 | +0.07717 | -0.06002 | 61/62 | 89.28% | -2.20 | +11.36 | +9.15 |
| TEMPO | 4 | +0.08721 | -0.05213 | 54/62 | 89.28% | +3.25 | +1.82 | +5.07 |
| TEMPO | 10 | +0.10370 | -0.01963 | 33/62 | 89.28% | +6.97 | -8.17 | -1.20 |
| TEMPO | 20 | +0.10924 | +0.00518 | 26/62 | 89.28% | +8.29 | -6.57 | +1.72 |

**Transfer · 118 proteins · 2 ns spacing**

| Configuration | ns | Δ MD | Δ shuffle | Wins | Support | Stay (pp) | Return (pp) | Net (pp) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| ATMOS | 2 | +0.03389 | -0.01640 | 113/118 | 71.18% | +8.44 | 0.00 | +8.44 |
| ATMOS | 4 | +0.05051 | -0.01274 | 100/118 | 71.18% | +13.49 | -4.82 | +8.66 |
| ATMOS | 10 | +0.08812 | +0.00197 | 37/118 | 71.18% | +19.68 | -11.13 | +8.55 |
| ATMOS | 20 | +0.11368 | +0.01397 | 22/118 | 71.18% | +20.85 | -12.70 | +8.15 |
| TEMPO | 2 | +0.03618 | -0.02803 | 115/118 | 66.71% | +18.71 | 0.00 | +18.71 |
| TEMPO | 4 | +0.07817 | -0.00849 | 66/118 | 66.71% | +27.35 | -11.97 | +15.39 |
| TEMPO | 10 | +0.15085 | +0.02728 | 25/118 | 66.71% | +34.51 | -24.61 | +9.89 |
| TEMPO | 20 | +0.19234 | +0.04313 | 10/118 | 66.71% | +34.75 | -21.99 | +12.77 |

<a id="cli100"></a>

## DynaFold · 100 steps

The ATLAS weights were evaluated with the public CLI setting of 100 steps. The paper describes 500 steps. ES samples ensembles, while FS generates a time series. Only FS receives temporal scores.

| Configuration | Cohort | Scored | L1 (Å) | L2 (Å) | L3 | L4 ΔBrier | Spacing | JSD |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| DynaFold-ES · ATLAS | Combined | 118/118 | 4.704 | 1.892 | — | — | 0.01% | 0.004163 |
| DynaFold-ES · ATLAS | ATLAS | 82/82 | 5.748 | 2.446 | — | — | 0.05% | 0.004510 |
| DynaFold-ES · ATLAS | Retro | 36/36 | 2.868 | 0.879 | — | — | 0.00% | 0.003685 |
| DynaFold-FS · ATLAS | Combined | 118/118 | 1.678 | 0.395 | 0.12813 | 0.09277 | 0.00% | 0.002630 |
| DynaFold-FS · ATLAS | ATLAS | 82/82 | 1.983 | 0.490 | 0.13252 | 0.09156 | 0.02% | 0.002551 |
| DynaFold-FS · ATLAS | Retro | 36/36 | 1.254 | 0.266 | 0.12323 | 0.09554 | 0.00% | 0.002630 |

<a id="control"></a>

## ProDy ANM · Control

50 samples using all nonzero modes around the first structure in replica 1, with mean RMSD set to 1 Å. Interpret proximity alongside the fraction of adjacent Cα separations outside 3.0–4.5 Å.

| Configuration | Cohort | Scored | L1 (Å) | L2 (Å) | L3 | L4 ΔBrier | Spacing | JSD |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| ProDy ANM · 1 Å | Combined | 118/118 | 0.994 | 0.380 | — | — | 27.13% | 0.001996 |
| ProDy ANM · 1 Å | ATLAS | 82/82 | 0.987 | 0.574 | — | — | 23.63% | 0.001940 |
| ProDy ANM · 1 Å | Retro | 36/36 | 1.029 | 0.327 | — | — | 30.31% | 0.002238 |

<a id="partial"></a>

## Partial cohorts

These estimates use only the scored proteins. Different missing proteins can change the scores. UniSim lacks two outputs, ordered ConfRover lacks nine ATLAS trajectories and ConfDiff-MD covers 76 proteins. Ordered ConfRover qualifies for the 36-protein ranking.

| Configuration | Cohort | Scored | L1 (Å) | L2 (Å) | L3 | L4 ΔBrier | Spacing | JSD |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| ConfDiff-MD | Combined | 76/118 | 2.542 | 1.154 | — | — | 0.00% | 0.003040 |
| ConfDiff-MD | ATLAS | 44/82 | 3.203 | 1.629 | — | — | 0.00% | 0.003896 |
| ConfDiff-MD | Retro | 32/36 | 1.942 | 0.849 | — | — | 0.01% | 0.001784 |
| UniSim | Combined | 116/118 | 6.709 | 2.316 | 0.34587 | 0.16060 | 0.92% | 0.010380 |
| UniSim | ATLAS | 81/82 | 6.800 | 2.121 | 0.34881 | 0.15593 | 0.95% | 0.010242 |
| UniSim | Retro | 35/36 | 6.540 | 2.594 | 0.34376 | 0.17142 | 0.85% | 0.010877 |
| ConfRover · ordered | Combined | 109/118 | 2.210 | 0.498 | 0.15727 | 0.13660 | 0.00% | 0.002731 |
| ConfRover · ordered | ATLAS | 73/82 | 3.025 | 0.585 | 0.16136 | 0.13099 | 0.00% | 0.003523 |
| ConfRover · ordered | Retro | 36/36 | 1.048 | 0.440 | 0.15346 | 0.14797 | 0.00% | 0.002350 |

<a id="native"></a>

## Native budgets · ATLAS

These 12 configurations use different sample counts. All estimates refer to the available ATLAS proteins. A missing score carries no penalty.

| Configuration | ATLAS | Frames | Spacing | L2 (Å) | Contact JSD |
| :--- | ---: | ---: | ---: | ---: | ---: |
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

<a id="ordered"></a>

## Ordered trajectories

A configuration enters a ranking only with complete scores for its selected cohort.

| Configuration | ATLAS | Retro | Total | Scope |
| :--- | ---: | ---: | ---: | ---: |
| MDGen | 82/82 | 36/36 | 118/118 | L1–4 |
| ProAR | 82/82 | 36/36 | 118/118 | L1–4 |
| BioEmu-2 | 82/82 | 36/36 | 118/118 | L1–4 |
| PVB | 82/82 | 36/36 | 118/118 | L1–4 |
| UniSim | 81/82 | 35/36 | 116/118 | L1–4 |
| ConfRover · ordered | 73/82 | 36/36 | 109/118 | L1–4 |
| PLaTITO-3M · LN64 | 82/82 | 36/36 | 118/118 | L1–4 |
| LQ-Molecule · neural 1 ns | 82/82 | 36/36 | 118/118 | L1–4 |
| LQ-Molecule · neural 2 ns | 82/82 | 36/36 | 118/118 | L1–4 |
| BioKinema · sqrt 1 ns | 82/82 | 36/36 | 118/118 | L1–4 |

<a id="ensemble"></a>

## Ensemble sampling

A configuration enters a ranking only with complete scores for its selected cohort.

| Configuration | ATLAS | Retro | Total | Scope |
| :--- | ---: | ---: | ---: | ---: |
| AlphaFlow 12L + template base | 82/82 | 36/36 | 118/118 | L1–2 |
| AlphaFlow 12L + template distilled | 82/82 | 36/36 | 118/118 | L1–2 |
| AlphaFlow base | 82/82 | 36/36 | 118/118 | L1–2 |
| AlphaFlow distilled | 82/82 | 36/36 | 118/118 | L1–2 |
| AlphaFlow + template base | 82/82 | 36/36 | 118/118 | L1–2 |
| AlphaFlow + template distilled | 82/82 | 36/36 | 118/118 | L1–2 |
| ESMFlow base | 82/82 | 36/36 | 118/118 | L1–2 |
| ESMFlow distilled | 82/82 | 36/36 | 118/118 | L1–2 |
| ESMFlow + template base | 82/82 | 36/36 | 118/118 | L1–2 |
| ESMFlow + template distilled | 82/82 | 36/36 | 118/118 | L1–2 |
| IDPFold2 | 82/82 | 36/36 | 118/118 | L1–2 |
| trFlow | 82/82 | 36/36 | 118/118 | L1–2 |
| aSAMc | 82/82 | 36/36 | 118/118 | L1–2 |
| aSAMt · 300 K | 82/82 | 36/36 | 118/118 | L1–2 |
| OriDynamics | 82/82 | 36/36 | 118/118 | L1–2 |
| ConfDiff-MD | 44/82 | 32/36 | 76/118 | L1–2 |
| DynaProt · M + J | 82/82 | 36/36 | 118/118 | L1–2 |
| Boltz-2 · MD | 82/82 | 36/36 | 118/118 | L1–2 |

## Download the aggregate scores

The standalone ATMOS evaluator uses the full 400 frames and separate controls. The common mdCATH comparison above uses 398 frames.

[All cohort rankings and intervals](data/rankings.csv)

[IDP and Mac-Diff](data/special_public.json)

[Trajectory scores by horizon and control](data/temporal.json)

[Trajectory metric definitions](data/definitions.txt)

[ATMOS evaluator](data/atmos_standalone.json)

[Additional and partial configurations](data/supplemental_scores.csv)

[Additional intervals](data/supplemental_intervals.csv)

[Additional horizons](data/supplemental_horizons.csv)

[Model versions, inputs and protocols](data/supplemental_protocols.csv)

[Units and aggregation](data/supplemental_metrics.csv)
