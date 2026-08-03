# Replicate-referenced temporal sensitivity

Status: post hoc audit only. The frozen scorecard is unchanged.

This audit reroutes the seven genuinely temporal verdicts from their production
class-specific operational references to the held-out MD replicate. It preserves
the time-destroyed floor, stored temporal raw quantities, all non-temporal metrics
and Layer 4. The merged reports therefore isolate the operational-reference choice
instead of accepting unrelated rerun drift.

Main results:

- The replicate and i.i.d. controls remain at post-gate rates 1.000 and 0.000.
- ConfRover changes from 0.247 to 0.397 (paired change +0.151; 95% CI,
  +0.055 to +0.247).
- MDGen changes from 0.134 to 0.122 (-0.012; -0.037 to 0.000).

The audit is floor-coupled rather than fully fit-decoupled. It supports a stable
anchor bracket and shows that intermediate model values depend on the operational
reference. It does not replace a leaderboard value or measure the fraction of
physical dynamics learned.

`analysis.json` is the human-facing summary. `complete.json` records the completed
run, merged reports are the sensitivity estimand, and files ending in `_raw.json`
retain the direct rerun before the non-temporal/L4 isolation merge.
