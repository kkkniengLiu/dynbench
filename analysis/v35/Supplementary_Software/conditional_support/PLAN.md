# Conditional support diagnostic: frozen before calculation

## Material Passport
Origin: academic-research-suite / experiment-agent; mode: run; date: 2026-09-21.
Verification status: PLANNED. This is post-hoc analysis of exposed cohorts.
User approved the bounded analysis and local submission revision; no new inference,
MD, thresholds selected by results, external upload, or submission is authorized.

## Question and inputs
Do matched-window contact prediction deficits remain when candidate and reference
both observe the initial binary contact state sufficiently often?
Use archived ATLAS common73 and Lockbox36 binary sequences from clock_order_v1,
which derives from the same corrected-coordinate inputs as the primary event
analysis. Validate sequence hash and reproduce every per-protein candidate and
reference score against event_protein_values.csv BEFORE using stratified results.
If reproduction fails, stop interpretation and diagnose provenance; never silently
substitute sequences, redefine contacts, or change original estimators.

## Fixed analysis
- Original 50 frames at 2 ns, 40 shared origins, horizons 1/2/5/10 frames,
  three cyclic MD roles; original Jeffreys smoothing (successes+0.5)/(n+1).
- A contact-origin-state cell is supported when BOTH candidate and reference have
  at least k origins, k=5 primary and k=10 sensitivity. k=0 preserves full set.
  Masks depend on origin counts only, never prediction errors or future outcomes.
- Also report candidate-zero-support and min-count strata 0, 1-4, 5-9, 10+;
  report coverage separately, never replace missing cells with zero error.
- For each contact, score candidate and reference on identical retained evaluation
  origins; average contacts, then available roles and horizons within protein.
  Report n proteins and missing role counts. Full-set result remains primary.
- Quantify evaluation-event coverage and prior-only fraction. Present threshold
  comparisons as conditional estimates, not causal attribution or independent
  confirmation; support conditioning changes the evaluation population.
- 100,000 paired protein bootstrap resamples; seed 20260921; one family of
  16 stratified candidate-minus-MD contrasts (2 cohorts x 2 models x 2 tasks x
  2 thresholds). Keep all contrasts and simultaneous Bonferroni percentile CIs.
- Constant probability 0.5 is a descriptive reference, Brier=0.25 exactly.
  No additional significance family or claim of full-state conditional propagation.
- No rarefaction claim: threshold matching is not exact count equalization and
  does not isolate transition-law error from estimator or representation effects.

## Resources and validation
Lightweight local CPU reanalysis only, no trajectory generation, no GPU; timeout
20 minutes. Monitor script process and progress. Preserve failed run receipts.
Check all unstratified protein means against archived values (<1e-12), score
enumerated synthetic binary sequences independently, verify selected real cells
by event-wise arithmetic, recompute aggregation and CIs with separate verifier.
Export compact sufficient counts, per-role/protein scores, complete summary,
source hashes, script hashes, runtime and verification receipt.

## Manuscript contract
Separate delivery folder: submission_NMI/submission_ready_20260921_nmi_v2.
Preserve title, six-result structure, all five main figures and established palette;
Fig2 unchanged. Only Fig3 colorbar/direction and ED5 legend repaired with existing
Python workflow. Move duplicate main Table2 to existing SI S9 (5 figures+1 table).
Retain one copy of duplicate SI ladders, renumber all cross references. Restore
per-domain/seed PVB/PLaTITO values from existing verified tables. Fix identified
three overclaims, update navigation, precise prediction definition, baseline and
Markov contrasts, disclosure, concise abstract/main text. Clean source metadata
without concealing scientific disclosure. Deliver complete PDFs, source/software,
change map and exact-file QA; preserve every prior delivery.

## Terminology ledger
Dynbench: benchmark; post-gate kinetic pass: temporal majority plus L4;
endpoint: same binary contact state at horizon; persistence: same state at every
saved frame; conditional support: initial-state origin count (not effective sample
size); independent MD: held-out replica probability estimator; Brier loss: mean
squared probability error (not classification accuracy).

## Figure contract
Fig3 quantitative grid retains all measurements and positions; colorbar gives
candidate-minus-MD Brier units, positive=worse. Existing Arial, model colors and
180 mm width; Python/matplotlib SVG/PDF/PNG. ED5 only relocates its misplaced
reference-audit legend. No new schematic or aesthetic redesign.
