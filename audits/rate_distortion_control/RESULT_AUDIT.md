# Rate-distortion control: final audit

Status: **PASS for a directional rate-error control**.

## Scientific question

Can Dynbench distinguish trajectories that contain the same authentic protein
conformations in the same proportions, remain geometrically admissible, but
move between states at a systematically different rate?

## Frozen construction

For each of the 82 ATLAS proteins, a reversible microstate Markov model was
fitted to the two fit replicates; the third replicate remained held out. Five
transition operators represented 0.25-, 0.5-, 1-, 2- and 4-fold rate
multipliers. Within each protein and seed, all five arms used the exact same
multiset of authentic fit-replicate coordinates. Only frame order changed.

The audit used five fixed seeds (11, 23, 47, 71 and 101), the production
Layer-4 contract and 2,000 protein-level bootstrap draws. Seeds were averaged
within protein before resampling.

## Integrity checks

- 82 of 82 official proteins completed.
- 2,050 of 2,050 requested protein-rate-seed cells were verified.
- All transformed transition matrices were row-stochastic and retained the
  fitted stationary distribution (maximum residual, 5.56e-17).
- All 410 protein-seed groups used one byte-identical coordinate multiset
  across the five rate arms.
- The held-out replicate was excluded from state-space fitting, transition
  fitting and coordinate emissions.
- Layer 2 was exactly invariant across rate arms (0.9901 at every rate).
- Layer-4 validity remained 0.9976-1.0000; the largest paired change was 0.0024.
- Independent local reanalysis reproduced the server analysis exactly.

The v1 preflight used independent finite chain samples and failed the marginal
matching requirement. It was stopped before a cohort result was produced and
is retained only in `PROTOCOL_v1_NO_GO.md`.

## Results

| Rate multiplier | State-change fraction | Layer 2 | Temporal Layer 3 | Layer 4 | Post-gate pass |
|---:|---:|---:|---:|---:|---:|
| 0.25 | 0.252 | 0.990 | 0.648 | 0.998 | 0.815 |
| 0.50 | 0.319 | 0.990 | 0.621 | 1.000 | 0.776 |
| 1.00 | 0.435 | 0.990 | 0.581 | 0.998 | 0.729 |
| 2.00 | 0.529 | 0.990 | 0.519 | 1.000 | 0.644 |
| 4.00 | 0.615 | 0.990 | 0.445 | 0.998 | 0.546 |

Relative to the 1-fold arm, 2-fold acceleration reduced temporal Layer 3 by
0.062 (95% CI, 0.044-0.080) and post-gate pass by 0.085 (0.049-0.124).
Four-fold acceleration reduced temporal Layer 3 by 0.136 (0.107-0.164) and
post-gate pass by 0.183 (0.124-0.239). Layer 2 was unchanged and Layer 4 moved
by at most 0.0024.

Slower chains moved in the opposite direction: the 0.25-fold arm increased
temporal Layer 3 by 0.067 (0.046-0.090). The response is therefore directional,
not a symmetric optimum around the fitted 1-fold chain. The fitted Markov
model is an adversarial control rather than a physical rate oracle.

## Claim boundary

This experiment supports the statement that Dynbench detects a systematic
acceleration of state transitions even when the coordinate multiset, ensemble
score and geometric admissibility are held fixed. It does not establish that
the 1-fold fitted chain is the physically correct rate, does not provide a
bidirectional rate calibration and does not replace any model leaderboard row.

