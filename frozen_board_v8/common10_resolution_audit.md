# v8 common-10-ns resolution audit

Status: **NO-GO for a common-resolution leaderboard**.

The common-10-ns experiment aligns ConfRover, MDGen and all four reference
baselines to an effective 10-ns interval. It is a sensitivity analysis, not a
replacement leaderboard.

## Decisive result

| row | temporal Layer 3 | Layer 4 valid | realdyn |
|---|---:|---:|---:|
| real-MD replicate | 0.921 | 1.000 | 1.000 |
| OU comparator | 0.817 | 0.378 | 0.378 |
| MSM comparator | 0.601 | 1.000 | 0.695 |
| i.i.d. time-destroyed floor | 0.543 | 1.000 | 0.744 |
| ConfRover | 0.853 | 0.781 | 0.781 |
| MDGen | 0.884 | 0.146 | 0.146 |

The i.i.d. floor destroys temporal order by construction yet passes realdyn on
61 of 82 proteins. A resolution at which the order-destroyed control passes is
not discriminating for temporal fidelity, irrespective of how the learned
models rank.

## Why this happens

At 10 ns the per-protein vote has weak support:

- the six audited rows have a median of only 2.0 to 3.0 informative temporal
  metrics;
- the support range is 2 to 5;
- only 12 to 18 proteins per row have at least four informative metrics.

The common-10-ns result therefore shows an **under-resolved temporal task**.
ConfRover's and MDGen's realdyn values at this interval largely track Layer-4
validity and must not be interpreted as a common-timescale kinetic ranking.

## Claim boundary

1. The ATLAS anchor dissociation remains defined at the fixed 1-ns reference
   resolution, where the i.i.d. floor is 0.00 and the real-MD replicate is
   0.951.
2. Deep-model temporal scores are reported at their documented native physical
   intervals and are diagnostic within a row.
3. No universal temporal ranking across the 1-, 10- and approximately 50-ns
   model outputs is claimed.
4. A future common-resolution benchmark must first require the time-destroyed
   control to remain at the floor and pre-specify a minimum temporal-support
   criterion.

Evidence:

- `audits/baselines_v8_common10_final/leaderboard.json`
- `audits/confrover_v8_common10_report.json`
- `audits/mdgen_v8_common10_report.json`
- `audits/temporal_support_audit_v8_common10.json`
