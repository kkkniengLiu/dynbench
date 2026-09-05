# Rate-distorted reversible-MSM control

Status: v2 frozen after the v1 single-protein preflight NO-GO and before the
first valid full-cohort run.

## Question

Can Dynbench distinguish trajectories that retain a matched equilibrium
distribution and valid protein conformations, but evolve with a systematically
incorrect transition rate?

## Construction

For each ATLAS-82 protein, fit one reversible microstate Markov model to the
two fit replicates only. The held-out third replicate is never used to fit the
state space, transition matrix, stationary distribution or emissions.

The fitted one-step transition matrix is transformed at five fixed rate
multipliers:

- 0.25x: `0.75 I + 0.25 P`
- 0.5x: `0.5 I + 0.5 P`
- 1x: `P`
- 2x: `P^2`
- 4x: `P^4`

All five matrices share the same stationary distribution. Within each protein
and seed, stationary state counts are rounded once to the held-out trajectory
length and one fixed multiset of authentic fit-replicate frames is drawn for
those counts. A sequential conditioned-path sampler then orders that exact
state and coordinate multiset under each rate-scaled transition matrix. Thus
all five rate arms contain exactly the same coordinates and differ only in
their microstate order. Every arm is evaluated at the declared 1-ns output
interval.

## Frozen design

- Protein set: the 82-protein official ATLAS split.
- Rate multipliers: 0.25, 0.5, 1, 2 and 4.
- Sampling seeds: 11, 23, 47, 71 and 101.
- Frames per generated trajectory: the held-out replicate length.
- Microstates: `max(2, min(20, n_fit_frames // 5))`.
- State basis: four reference-fit TICA modes, with PCA fallback.
- Transition counts: accumulated within each fit replicate; replicate
  boundaries never contribute transitions.
- Reversibility: directed counts are symmetrized before row normalization.
- Marginal matching: the coordinate multiset is byte-identical across all five
  rates within a protein and seed; its checksum is verified before scoring.
- Layer 4: the production pair-normalized clash contract and calibrated
  absolute ceiling.
- Aggregation: average seeds within protein, then bootstrap proteins 2,000
  times. Seeds are not treated as independent proteins.

## Primary comparisons

The two pre-specified primary contrasts are 0.25x versus 1x and 4x versus 1x.
For each contrast report paired changes in:

1. Layer-2 ensemble informative-pass fraction;
2. temporal Layer-3 informative-pass fraction;
3. Layer-4 validity;
4. post-gate kinetic pass.

The control supports the intended interpretation when rate distortion lowers
temporal evidence while leaving ensemble evidence and geometric/fluctuation
admissibility materially unchanged. The numerical stability condition is an
absolute point-estimate change no larger than 0.05 for both Layer 2 and Layer 4.
Temporal changes are reported with paired 95% bootstrap intervals rather than
converted into a new benchmark threshold.

## Integrity gates

The run aborts if any transformed matrix is not row stochastic, does not retain
the fitted stationary distribution to `1e-10`, changes the coordinate
multiset across rates, uses the held-out replicate in fitting, changes the
official protein set, produces non-finite coordinates or omits a requested
cell. This audit is a sensitivity experiment and never replaces a frozen
leaderboard row.
