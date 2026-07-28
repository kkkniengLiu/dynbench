# Failure stratification of the ordered deep model (ConfRover) — evidence note

**Motivation.** Wefers et al. (Nat Methods 2026) do not report a single accuracy; they
*stratify* failure by biologically meaningful subset (fine-grained compartments,
multilocalizing proteins, pathogenic mislocalizing variants). We apply the same lens to
dynbench's only physically-valid ordered deep model, ConfRover (n = 73), stratifying its
per-protein realdyn / L4-validity / L3-kinetic pass by three physical descriptors already
recorded per protein: flexibility (`ens_spread_rmsf_ref`), collectivity/linear-response
(`anm_dir_predict_r2_ref`) and residue count L (from the submission). Script:
`audits/failure_stratification.py`; machine-readable: `audits/failure_stratification_evidence.json`.

## Finding — failure is NOT uniform; it decomposes

**1. Kinetic accuracy is uniform.** ConfRover's pre-gate L3 kinetic pass fraction is flat
across all three descriptors (Spearman p = 0.12 / 0.37 / 0.76, all n.s.). It reproduces
kinetics poorly *everywhere* — the kinetic deficit is not localised to a hard protein class.

**2. Physical-validity (L4) failure is strongly stratified, along two independent axes.**

| descriptor | L4-valid low→high tertile | Spearman rho | p |
|---|---|---|---|
| length L (39→554) | **0.46 → 0.54 → 0.88** | +0.37 | **0.001** (survives Bonferroni α=0.0056) |
| collectivity ANM r² | 0.46 → 0.62 → **0.80** | +0.30 | 0.008 |
| flexibility RMSF | 0.71 → 0.71 → **0.48** | −0.23 | 0.046 |

RMSF and ANM r² are strongly anti-correlated (rho = −0.66, p < 0.001) = **one anharmonicity
axis** (floppy ≡ low collectivity). Length is independent of both (rho ≈ 0, p > 0.5) = a
**second, orthogonal size axis**. So L4 failure has two independent drivers.

**3. Failure mode = INVALID_GEOMETRY, not under-dispersion.** Among short proteins 10/24 are
geometrically invalid (bad virtual-bond geometry / clashes) vs 1/24 among long; among floppy
proteins 10/24 vs 4/24 among rigid. TOO_COLD is rare (5/73 overall). ConfRover's autoregressive
rollout **produces invalid geometry on small and anharmonic proteins**, while staying intact on
large, rigid, collectively-moving folds.

**4. Genuine model failure, not unresolved reference regions.** The replicate oracle passes realdyn in
**every** stratum (0.89–1.00 across all tertiles of all three descriptors), so the stratified
collapse is a property of the model, not of a subset lacking replicate-resolvable signal.

## Headline (one sentence for the draft)
> For the one physically-valid ordered deep model, the failure is not uniform: kinetic accuracy
> is uniformly low across flexibility, collectivity and size, whereas its rollout's *physical
> validity* collapses along two independent axes — protein size (short proteins invalid;
> Spearman rho = +0.37, p = 0.001) and anharmonicity (floppy / low-collectivity proteins invalid;
> rho = +0.30, p = 0.008) — with the replicate oracle valid in every stratum, so ordered
> generation stays geometrically intact only on large, rigid, collective folds.

## Caveats (state in text)
- n = 1 ordered model (ConfRover): a within-model decomposition, **not** a claim about all
  ordered models (consistent with the paper's "scarcity, not systematic failure" boundary).
- Multiple comparisons (3 descriptors × 3 fields): length-L4 survives Bonferroni; the
  anharmonicity axis (RMSF + collectivity, two correlated descriptors pointing the same way)
  is a consistent second axis at nominal significance.
- Length range 39–554 is the *covered* set; the 9 largest ATLAS proteins (>567) are absent
  (autoregressive KV-cache OOM), so the size axis is measured below that ceiling.
