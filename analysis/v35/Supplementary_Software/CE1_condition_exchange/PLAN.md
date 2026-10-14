# CE1 result closure, 2026-10-12

## Material Passport
- Origin Skill: academic-research-suite / experiment-agent (run + validate).
- Status: APPROVED_POSTPROCESSING; not a new experiment or confirmation cohort.
- Authority: author accepted the Oct11 closure plan with “执行”.
- Scientific contract: unchanged `audits/condition_exchange_20261009/PROTOCOL.md`.

## Scope and precedence
Preserve V28, the A2 archive, all CE1 preparation failures, generation receipts,
seeds, contacts and thresholds. No new MD/model generation or Lockbox use. Export
the 48 verified B branches on 4GPU; reuse the 48 already exported A2 A branches.
First recheck exact manifest coverage and source hashes, native time arrays,
coordinates, states, roles and scientific-versus-technical identities. An export
failure stops scientific scoring, with its receipt retained.

## Implementation fixed before outcome inspection
- Full64 / initial-bit-equal / initial-bit-different strata, both proteins, both
  tasks, all 2/4/10/20ns horizons. Primary:20ns, first four generator draws.
- Target always belongs to held-out origin A or B, including swapped inputs.
  Persistence excludes t0 and tests every sampled positive time through T.
- Gains = swapped loss minus correct loss, equal weighting of A and B.
- Include MD correct/swapped positive control, equal mixture of separately
  smoothed A/B probabilities, history iid (same marginal raised to T/2 for
  persistence), constant0.5, correct/swapped unchanged-initial-bit predictors.
- Four MD reference and four disjoint MD outcome branches per origin. Report
  second-four and all-eight generator point estimates as diagnostics, not new
  confirmation or equal-cost comparisons. Keep native frame0 mismatches.
- 10000 whole-branch bootstrap draws, seed6100920, reset per protein; no pooled
  two-protein inference. Freeze index-block order: MDGen-A, MDGen-B,
  ConfRover-A, ConfRover-B, MDref-A, MDref-B, MDeval-A, MDeval-B. Each block
  samples four indices independently; retain these same indices across tasks,
  horizons, contacts, strata and paired predictors. Preserve indices as evidence.
- Conditional percentile95 intervals, no p-values, no multiple-testing claim.
  MD contrast unresolved => lack of generator gain is inconclusive on that
  stratum. Negative/unresolved cells stay in all output tables.

## Verification and deliverables
1. Isolated source export, inventory, full-state arrays and read-only receipts.
2. New aggregator + software fixtures; core targets/point gains checked against
   the frozen exchange functions. Separate explicit-loop arithmetic and bootstrap
   interval verification; record numerical precision, not merely process exit.
3. Whole-contact and per-contact tables, all baselines, uncertainty and complete
   provenance; result report includes all eleven statistical-misuse checks.
4. Only after passing numerical checks, locally integrate evidence in a preserved
   successor to V28, using a compact SI table first, not a main-figure redesign.
5. Update cover letter/reporting content against the actual new manuscript,
   validate PDFs and upload-package contents. No external release or submission.

Scientific CPU analysis stays on the approved group server; local arithmetic
replay and manuscript/PDF work only. No automatic retry. Diagnose implementation
failures, preserve them, and write a versioned repair before proceeding.
