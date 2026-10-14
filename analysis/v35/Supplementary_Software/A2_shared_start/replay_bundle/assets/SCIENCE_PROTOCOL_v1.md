# A2: fixed protein-coordinate start, multiple independently generated futures

## Material Passport

- Origin skill: academic-research-suite / experiment-agent, run + validate.
- Date: 2026-09-29; version: A2-development-v1.
- Scope: two already exposed Deep8 proteins, one starting conformation each.
- No population-generalization or new-protein confirmation claim.
- Standing user authorization covers implementation and group compute. GPU jobs
  require a verified idle, project-allowed device; this file does not launch them.

## Question and fixed inputs

Does an event-prediction discrepancy remain when the generators and MD receive
the same protein geometry, rather than only sharing a binary contact state?
This tests a narrower conditioning explanation, not irreducible model bias.

Use 9KVU_1 and 9V62_1, the two shortest Deep8 proteins, selected before new
outcomes. Inputs are attempt_03/model_start.pdb and the original exported full
system md.gro; preflight verified periodic-image coordinate agreement. Keep
MDGen float32 atom14, unmodified 250-frame/0.4ns checkpoint block, ConfRover
100-frame/1ns block. Common scoring grid is 0,2,...,20ns. Sample exact recorded
times with tolerance1e-4ns; do not interpolate or relabel frame indices as time.

## Contacts and origin

Reuse the existing B3 role0 contacts, selected solely on the original rep1
0--200ns prefix (201frames at1ns). Independently rederive them from the frozen
Deep reference NPZ and require exact identity/order with B3 before freezing.
Selection: sequence separation>=4, C-alpha distance<8A, occupancy[0.1,0.9],
>=2 observed switches, top64 by 4*occupancy*(1-occupancy)*log(1+switches),
ties by pair indices. No selection on new branch outcomes or model error.
Zero contacts => NO_SELECTED_CONTACTS, not an automatic pass.

The shared origin state is calculated directly from model_start.pdb, with
zero-based model residue indices. No atom padding or invented coordinates.
Report how close selected starting distances are to8A; do not remove ambiguous
contacts post hoc. Verify every scored branch's frame0 matches these contact
states. A mismatch gives START_STATE_MISMATCH, not silent origin relabelling.
Coordinate initial-state fidelity and contact agreement are separate diagnostics.

## Branch allocation, seeds and cost

For each protein, new MD branch01--04 estimate reference probabilities;
branch05--08 are heldout outcomes. All8 start from the same full-system snapshot
with separate300K velocities, retaining documented force-field/coupling settings.
Source200ns history selects events; it is not a scored heldout branch.
New branches:20ns each,8 per protein,320ns total; original smoke seeds excluded.
MD9KVU seeds29093001--29093008; MD9V62 seeds29093101--29093108.
Model draw01--08 seeds:MDGen9KVU29094001--008,9V6229094101--108;
ConfRover9KVU29095001--008,9V6229095101--108.
Technical inference preflight must use a separate draw/seed and is not scored.

Matched-draw primary: model draw01--04 versus MDbranch01--04, evaluated against
the identical four heldout branches05--08. Budget1,2,4 uses fixed prefixes, not
the best subset;4 is primary. Model draws05--08 support a separate repeated
four-draw diagnostic and an8-draw descriptive prediction. The8-draw prediction
has no equal-budget8-MD comparator and must never be labelled one.
Report generated physical length, scored prefix length, runtime and MD cost:
equal draw counts do not mean equal compute or total generated trajectory length.

## Targets and estimators

For each chosen pair, let s0 be its binary state at the fixed protein start.
Endpoint atT: y=1 iff s(T)=s0 (initial-state return, not first passage).
Persistence toT: y=1 iff s(t)=s0 at every sampled t=2,4,...,T ns.
This includes initially noncontact states and misses sub-grid exits. It is not
continuous-time survival, a full dwell-time distribution or drug residence time.
One origin per independent branch only; do not harvest overlapping windows.

For each task/pair/horizon, estimate probability as (successes+0.5)/(draws+1).
Apply the same single Jeffreys pseudocount to candidate and MD estimators.
Primary scoring is mean squared probability error (Brier loss) against binary
heldout outcomes, equal weighting of contacts and of the four heldout branches.
Report pair and branch losses, not only aggregate means.
Primary horizon20ns;2,4,10ns are diagnostics. Report both tasks for both models.
No total score combining tasks or gates. L3/L4 labels do not filter predictions.

Baselines: unchanged-state prediction p=1 for both targets; p=0.5; source-history
i.i.d. occupancy (same-state marginal for endpoint, marginal^(T/2) for persistence).
Fit history occupancy on the frozen0--200ns prefix at the common2ns spacing,
with the same0.5 pseudocount. No new outcome is consulted by any predictor.

## Uncertainty and missingness

Save the primary candidate-minus-reference paired Brier difference per protein,
task and horizon. For primary4-draw predictions only,10000 bootstrap replicates,
seed2026092902: independently resample four candidate draws and four MDreference
branches, then resample four heldout branches **jointly for both predictors**.
The branch index resampling applies jointly to every contact/horizon within a
trajectory. Do not bootstrap contacts as independent biological replicates.
Percentile95% intervals are small-sample conditional Monte-Carlo uncertainty for
this exposed starting snapshot, not calibrated population confidence intervals.
No p-values or field-wide significance claim; n_proteins=2 and n_starts=1 each.
Equal-weight two-protein summaries, if shown, are descriptive only.

Retain all fixed identifiers, technical failures and incomplete branches. Main
estimates require all4 candidate,4reference and4evaluation branches; missing
inputs yield INCOMPLETE, never available-case scoring presented as full-budget.
No imputation, substitute seeds, or changing horizon after an adverse result.
Do not launch fullMD until model-generation start/clock feasibility is resolved.

## Known-answer verification before real scoring

Exhaustively enumerate short binary paths and hand-recompute endpoint/continuous-
saved-frame persistence; test recrossing and initially noncontact cases.
Check8A equality convention, exact-time grid selection, missing/duplicate times,
nonbinary/nonfinite input, topology mismatch, initial-state mismatch, missing
branches, ID overlap and probability estimator arithmetic. Compare vectorized
losses and bootstrap replay against independently implemented loops.
Re-run frozen event selection and compare fingerprints. A test pass is software
verification, not a biological result. Preserve the original failed tests and
document any correction before repeating a test attempt.
