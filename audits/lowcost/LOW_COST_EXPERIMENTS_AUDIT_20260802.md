# Low-cost evidence audit, 2026-08-02

## Scope and frozen boundaries

These post hoc experiments test two bounded questions without changing the
frozen v8 scorecard, model task labels, metric definitions, thresholds or
leaderboard values.

1. Can learned unordered ensembles retain their distributional score after an
   arbitrary synthetic order is imposed?
2. Across a tested reference-only grid, how do sampling interval and frame
   support affect the empirical reference-to-shuffled-floor range?

The experiments are diagnostics. They do not create a physical clock for an
ensemble model, establish a universal temporal-resolution cutoff or replace a
scorecard row.

## Learned-ensemble synthetic-order stress test

Completed on BioEmu, P2DFlow and Str2Str with ten independent permutations of
one fixed 50-frame set per protein. One BioEmu protein with fewer than 50 frames
was excluded. Coordinate hashes verify that the selected frame set is invariant
across seeds, every protein receives ten distinct order hashes, and no selected
model frame matches the held-out reference coordinate fingerprint.

| model | n | Layer 2 | temporal Layer 3 mean | temporal Layer 3 range |
|---|---:|---:|---:|---:|
| BioEmu | 81 | 0.455 | 0.096 | 0.065 to 0.111 |
| P2DFlow | 65 | 0.672 | 0.130 | 0.099 to 0.158 |
| Str2Str | 82 | 0.227 | 0.103 | 0.087 to 0.116 |

Layer 2 is exactly invariant across all orders. The temporal values are
within-model stress-test diagnostics. Model support is 50 frames whereas the
standard reference support is 101 frames, so no cross-arm normalisation or
post-gate model ranking is reported. The production models remain unordered and
their kinetic scorecard entries remain NA.

Primary evidence:

- `audits/lowcost_results_20260802/full50_v2/model_order_stress/model_order_stress_summary.json`
- `audits/lowcost_results_20260802/full50_v2/model_order_stress/complete.json`
- `audits/lowcost_results_20260802/full50_v2/model_order_stress/reports/`
- `audits/model_order_stress.py`

## Layer-4 all-atom feasibility pilot

The pilot is a **NO-GO METHOD** result, not independent validation of Layer 4.
PULCHRA reconstruction followed by PDBFixer/OpenMM minimisation was tested on one
ConfRover protein for both model and reference frames. The reference itself
moved by approximately 0.62 Angstrom at the C-alpha level, exceeding the frozen
0.25-Angstrom feasibility limit. Because the backmapping/minimisation pipeline
does not preserve a known-valid reference closely enough, it cannot serve as an
independent all-atom validator. The planned larger pilot was therefore stopped.

This negative feasibility result is excluded from the manuscript evidence. A
valid all-atom audit requires native all-atom model outputs or a separately
validated reconstruction protocol.

Primary evidence:

- `audits/l4_allatom_pilot/complete.json`
- `audits/l4_allatom_pilot/l4_allatom_pilot.json`
- `audits/L4_ALLATOM_PILOT_NO_GO.md`

## Temporal-resolution curve

### Invalidated first pass

The first 252-cell pass in `lowcost_results_20260802/full50` is retained only
as a failure audit. Its i.i.d. floor was sampled from the reference replicates
after temporal downsampling. At 10 ns this reduced the equilibrium sampling
pool from the production-compatible 202 native 1-ns frames to 22 frames and
spuriously widened the reference-to-floor gap. The resulting curve is invalid
and must not enter a figure, manuscript claim or release conclusion.

### Corrected pass

The corrected implementation samples each i.i.d. floor from the complete
native 1-ns A+B fit pool and only then assigns the sampled independent frames
to the tested output contract. A one-protein 10-ns regression emitted 11
frames, recorded a 202-frame floor pool and sampled up to index 192, proving
that the obsolete 22-frame path was not used. The held-out C replicate remains
the evaluation target and never enters the floor pool.

The corrected reference-only 252-cell audit writes to the separate
`lowcost_results_20260802/full50_v2` namespace. All 252 cells completed and the
independent verifier reproduced all 12 curve conditions after checking 287
manifested artifacts.

| arm | interval (ns) | frames | horizon (ns) | oracle minus floor | 95% CI | median informative metrics | resolved |
|---|---:|---:|---:|---:|---:|---:|---|
| fixed horizon | 1 | 101 | 100 | 0.961 | 0.912 to 0.999 | 4 | yes |
| fixed horizon | 2 | 51 | 100 | 0.767 | 0.682 to 0.847 | 3 | yes |
| fixed horizon | 4 | 26 | 100 | 0.535 | 0.444 to 0.616 | 2 | no |
| fixed horizon | 5 | 21 | 100 | 0.472 | 0.386 to 0.550 | 2 | no |
| fixed horizon | 10 | 11 | 100 | 0.059 | 0.040 to 0.079 | 3 | no |
| fixed horizon | 20 | 6 | 100 | 0.063 | 0.042 to 0.088 | 3 | no |
| fixed horizon | 50 | 3 | 100 | 0.023 | 0.009 to 0.038 | 1 | no |
| fixed frames | 1 | 11 | 10 | 0.061 | 0.038 to 0.088 | 3 | no |
| fixed frames | 2 | 11 | 20 | 0.039 | 0.023 to 0.057 | 3 | no |
| fixed frames | 4 | 11 | 40 | 0.060 | 0.040 to 0.081 | 3 | no |
| fixed frames | 5 | 11 | 50 | 0.051 | 0.034 to 0.071 | 3 | no |
| fixed frames | 10 | 11 | 100 | 0.061 | 0.039 to 0.086 | 3 | no |

Under the post hoc operational gate, only the 1- and 2-ns fixed-horizon
conditions are reportable. The 4- and 5-ns conditions retain a numerical gap
but fail the median-support criterion. Every fixed-11-frame condition is
unresolved. The result supports the joint dependence on sampling interval and
observation horizon on this ATLAS grid, not a universal temporal-resolution
cutoff.

The first completed archive included a live `finalize.log` in its own manifest;
the log changed after hashing and caused the independent package check to fail.
No scientific report was affected. The finalizer now excludes its live log,
and the corrected archive round trip verifies cleanly.

Final evidence:

- `audits/lowcost_results_20260802/full50_v2/complete.json`
- `audits/lowcost_results_20260802/full50_v2/temporal_resolution_curve/temporal_resolution_curve.json`
- `audits/lowcost_results_20260802/full50_v2_independent_verification.json`
- archive: `audits/lowcost_results_20260802/full50_v2_20260802.tar.gz`
- archive bytes: 27,878,017
- archive SHA-256: `cc6fa937fac5b286a2299abf21677c1111e2d4f31d7edec055197769c0487e0d`
