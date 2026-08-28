# Lockbox-36 PBC-v2 result audit

Date: 2026-08-28

## Decision

**PASS for local scientific interpretation and manuscript integration.** The
Broad and Deep PBC-v2 score matrices are complete, hash-verified and
independently reproduced at the primary point-estimate level. The results and
Extended Data Fig. 6 are integrated in the manuscript and released publicly in
Dynbench 1.0.0, which corresponds to internal evidence revision v9. The frozen
v8 ATLAS board remains unchanged. The release passed manifest, ZIP round-trip
and clean-room analysis verification and carries a separate SHA-256 checksum
sidecar.

The pre-PBC score matrix is permanently invalid. Wrapped trajectories produced
discontinuous C-alpha chains and inflated reference RMSF envelopes. It must not
be used for scientific interpretation.

## Frozen evidence chain

- Invalidated v1 record: `SCORING_V1_INVALIDATION.json`, SHA-256
  `fb8e76b4f379a01dd1e5d8523fb8004098164c507f50152e02c70abfbf604fed`.
- PBC-v2 scoring freeze: `SCORING_FREEZE_PBC_v2.json`, SHA-256
  `9e9d999e2281f1e5620122ba7af578105e754327fa43fa6caafc42d9b6620c02`.
- Assembled scoring-input marker: SHA-256
  `1a25565f5064b9a90af0b0080afda04433b8cbeeb9d83894da2ffd335a0ea7c5`.
- Broad analysis: SHA-256
  `9d582f822e78f1e0a1ed3d9e07d1f51e8199ad2cbd41b3e8cd2930db8fc3eb63`.
- Deep analysis: SHA-256
  `4a51f39b700c113b83b64473f5efa5050ad861243346071e275263856c67a7da`.
- Independent result verification: PASS, SHA-256
  `221ca601d8283c3031237b65310e7c807e1bcc1ecf027126f82e0f23cfbb1dda`.
- Deep reference geometry QA: 8/8 PASS, SHA-256
  `f4e477acb2e8074ac7b76980c5e2160f3656a737623c968d1f1bfd028f501e6a`.

All 36 Broad reports and all 8 Deep reports match the byte counts and SHA-256
values in their completion markers. The independent verifier did not import the
production analysis modules and reproduced the four model point estimates and
both paired model differences exactly.

## Primary results

### Broad, 36 proteins, 200-ns references

The 1-ns contract is resolved in all 15 reportability-grid cells. The held-out
reference pass rate is 1.000 and the i.i.d. floor is 0.000.

| Model | Post-gate pass | 95% CI | Temporal-majority pass | L4 valid |
|---|---:|---:|---:|---:|
| ConfRover | 0.111 | 0.028 to 0.222 | 0.306 | 0.361 |
| MDGen | 0.583 | 0.417 to 0.750 | 0.778 | 0.694 |

The paired ConfRover-minus-MDGen difference is -0.472 (95% CI, -0.667 to
-0.250). The mechanism decomposition shows that the difference is not caused
by one gate alone. ConfRover passes the temporal majority on 11/36 proteins and
L4 on 13/36; MDGen passes them on 28/36 and 25/36, respectively.

BioEmu remains NA by task for temporal endpoints and is reported only for L2
and L4. BioKinema has verified outputs for 32/36 proteins, but its 10-ns Broad
contract is unresolved under the primary support gate (median two informative
temporal metrics; 5/15 sensitivity-grid cells resolved). Its kinetic estimate
is therefore not a primary interpretable result.

### Deep, 8 preselected proteins, 1-us references

The 1-ns Deep contract is resolved in all 15 reportability-grid cells. Ten
100-frame windows are averaged within each protein before protein-level
inference.

| Model | Anchor-gap attainment | 95% CI | Native-rollout L4 valid |
|---|---:|---:|---:|
| ConfRover | 0.078 | 0.000 to 0.213 | 0.250 |
| MDGen | 0.481 | 0.192 to 0.727 | 0.625 |

The paired ConfRover-minus-MDGen window-averaged pass difference is -0.388
(95% CI, -0.650 to -0.150). Deep is a trajectory-length and support sensitivity,
not an independent second ranking.

BioKinema has 7/8 technically evaluable Deep outputs. With 101 reference frames
at 10 ns, its contract becomes reportable in all 15 grid cells, unlike Broad.
Only the primary generated sample passes on one of seven proteins; the other
four samples pass on none. This is secondary, low-coverage evidence and is not
a cross-contract comparison.

## Training-overlap sensitivity

The original overlap file covered only 7/36 final proteins and is insufficient
for the frozen model panel. A complete post-result screen was therefore run on
all 36 frozen model sequences against the disclosed ATLAS and mdCATH corpora at
30% aligned identity and 50% query coverage. It flags 9/36 proteins.

After removing all nine flagged proteins, the Broad pass rates are 0.148 for
ConfRover and 0.593 for MDGen; the paired difference is -0.444 (95% CI,
-0.667 to -0.185). In the unflagged Deep subset (6 proteins), the corresponding
window-averaged rates are 0.017 and 0.500, with a paired difference of -0.483
(95% CI, -0.767 to -0.167). The observed reversal therefore is not driven by
the disclosed-corpus overlap flags. This screen does not prove absence of
overlap with undisclosed training data.

## Interpretation boundary

The prospective lockbox was designed to test anchor separation, reportability
and failure taxonomy. Preservation of the ATLAS model ordering was explicitly
not required. The result supports three claims:

1. The calibrated reference-versus-floor separation reproduces prospectively.
2. Model ordering is dataset dependent; a frozen benchmark should diagnose this
   dependence rather than present one dataset's leaderboard as a universal rank.
3. Longer reference support can convert a coarse-time contract from unresolved
   to reportable, as observed for BioKinema at 10 ns.

The result does not establish universal superiority of MDGen, cross-architecture
generalisation, or complete absence of training overlap. The dedicated narrative
and figure audit is complete. No existing frozen leaderboard row was overwritten;
Lockbox-36 remains a prospective validation arm with its own evidence chain.
