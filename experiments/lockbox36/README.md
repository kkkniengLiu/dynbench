# Dynbench prospective Lockbox-36

This directory contains the prospective external-validation experiment for
Dynbench. It is intentionally isolated from the frozen ATLAS leaderboard and
does not modify the v8 scoring protocol.

## Scientific purpose

The experiment tests whether the benchmark's qualitative measurement claims
replicate on proteins selected after the evaluated model checkpoints were
fixed:

1. independent MD replicates remain distinguishable from an order-destroyed
   equilibrium floor;
2. ordered generators contain less reproducible short-timescale temporal
   information than held-out MD under the same evaluation contract;
3. temporal failure, geometric inadmissibility, and an unresolved sampling
   contract remain separable outcomes;
4. ensemble-only generators remain not-applicable to temporal tests.

No model ranking is a required success condition. Protein identities,
replicate roles, endpoints, exclusions, bootstrap rules, and gate thresholds
must be frozen before any model output is scored.

## Completed dataset

- Broad arm: 36 soluble monomeric proteins, 60-300 residues, three independent
  200-ns MD replicates saved every 10 ps.
- Deep arm: eight proteins selected before MD results are inspected. The three
  broad-arm replicates are extended to 1 us.
- Force field: CHARMM36m with CHARMM-modified TIP3P water and 150 mM NaCl,
  matching the published ATLAS simulation family.
- Models: ConfRover and MDGen are the primary ordered-model contracts;
  BioKinema is a secondary contract-audit model; BioEmu is an ensemble-only
  applicability control.

## Frozen execution order

1. Run `select_candidates.py` and preserve the raw RCSB response.
2. Validate coordinates and run the sequence-overlap screen.
3. Write and hash `candidate_manifest.locked.json`.
4. Prepare one technical pilot system and run 100 ps NVT, 100 ps NPT, and a
   1-ns production smoke test.
5. Only after all pilot checks pass, launch broad-arm production.
6. Freeze the deep-eight identities before viewing broad-arm kinetic results.

Heavy simulation work ran on cylab. The public evidence package stores the
frozen protocol, portable inputs, PBC-v2 per-protein reports, analysis code,
manifests, summaries and checksums. Raw solvent trajectories remain outside
the repository because of their size.

## Final status

Broad reference MD completed for 36 proteins and Deep extensions completed for
the eight preselected proteins. The first score matrix is permanently invalid
because wrapped periodic coordinates broke local C-alpha chains. PBC-v2 rebuilt
whole molecules before C-alpha extraction, froze the corrected scoring chain
before its scientific results were viewed and completed 36/36 Broad and 8/8
Deep reports. The canonical result and provenance audit is
`audits/pbc_v2/PBC_V2_RESULT_AUDIT.md`.
