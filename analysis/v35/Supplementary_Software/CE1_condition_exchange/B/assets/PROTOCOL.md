# CE1: condition exchange at two historical protein geometries

## Material Passport
- Origin Skill: academic-research-suite / experiment-agent
- Mode: run; user instruction 2026-10-09: start the other experiments.
- Status: PROSPECTIVE_B_EXTENSION_OF_EXPOSED_A2; development, not confirmation.
- A2, existing manuscript, Lockbox splits and historical failures remain unchanged.

## Question and selection rule fixed before extracting B
Does supplying the correct starting protein geometry improve prediction compared
with supplying another geometry of the same protein? Distinguish this from simply
predicting the protein's usual contacts, and from copying the initial contact bit.

Reuse A2 A (rep1 terminal 200 ns) for 9KVU_1 and 9V62_1. Select B at exactly
100 ns, the midpoint of the same previously exposed 0--200 ns history, for BOTH
proteins. Do not search times, maximize separation, select using A2 losses, or
replace a pair if it fails to show a conditional contrast. Extract all atoms and
native periodic box from archived md.xtc, using its native md.tpr. Rehash the
original completion record and archived trajectory. If 100 ns is missing or
preparation fails, stop that route; no alternative time or protein.

This choice is made after A outcomes were seen. B futures are new; the combined
analysis is an exposed development experiment, not two untouched confirmations.

## Frozen input and generation contract
Reuse the exact 64 A2 contacts per protein, order and history occupancies; do not
select contacts on B futures. Compute B origin states from supplied model_start.
Record A/B initial-state-equal and initial-state-different masks and aligned CA
RMSD. Keep all contacts. Empty strata are undefined, not zero or a pass.
Use the same atom14 convention, checkpoints, diffusion settings, sequence/MSA
caches, physical force field and simulation conditions as A2. Remap filesystem
paths only. No external model/API or new sequence uploads. Source full-system
topology, thermostat/barostat, ion counts, force field, water and background salt
provenance are inherited explicitly; do not describe this as a salt intervention.

B native model output: MDGen 250 frames at 0.4 ns; ConfRover 100 at 1 ns. No
interpolation or rollout concatenation. MD 20 ns, dt=0.002 ps, saved every 10 ps,
independent 300 K velocities; otherwise original md_target.mdp parameters.
Scoring times are 0,2,...,20 ns; 20 ns primary, 2/4/10 ns diagnostics.

New B budget: 2 proteins x 8 MD branches x 20 ns = 320 ns and 2 proteins x
2 generators x 8 draws = 32 model draws. No extension or outcome-based repeats.
For each protein, MD1--4 estimate probabilities, MD5--8 are held-out outcomes;
model1--4 primary, model5--8 repeated-four diagnostic, all8 descriptive only.
Seeds: MD 1010090101--0108 / 1010090201--0208; MDGen 1610090101--0108 /
1610090201--0208; ConfRover 610090101--0108 / 610090201--0208.
Technical seeds: MD smokes 1010090901/0902; MDGen 1610090901/0902;
ConfRover 610090901/0902. Technical 20 ps smokes and four native GPU draws are
excluded from scientific estimates. All native-start deviations remain diagnostic.

## Primary estimand, before B generation
For target origin u in {A,B}, keep the target defined by external initial state
s_u. For either input condition v, endpoint target is I[s_v(T)=s_u]; persistence
is I[s_v(t)=s_u for every sampled t=2,...,T]. Do NOT rebase swapped predictions
on their own source state or score only contacts where the model succeeds.
Probability estimate (successes+0.5)/(draws+1), including the MD comparator.

For each protein/model/task, primary gain is equal-weight mean over u=A,B of
loss(swapped input, same outcomes_u)-loss(correct input, same outcomes_u).
Positive means correct conditioning helps. Report individual origins as well.
Report full64 and predeclared initial-bit-equal/different strata separately.
Only the equal-bit stratum can support information beyond the initial binary bit.
No minimum coverage filter or favourable subset search; show stratum counts.

Controls: the same correct-versus-swapped comparison for independent MD using
reference1--4 and heldout5--8; fixed equal mixture of A/B estimated probabilities
(average two separately Jeffreys-smoothed four-draw probabilities); old-history
occupancy and p=0.5; unchanged-source-bit predicts I[s_v(0)=s_u] for both tasks.
The mixture uses twice the reference generation budget and is not advertised as
an equal-cost competitor. Do not compare to published application tolerances.

Uncertainty: 10,000 whole-branch bootstrap draws, seed 6100920. Resample A/B
candidate probability branches separately, A/B MD reference branches separately,
and A/B evaluation branches separately; reuse indices for all contacts, horizons,
strata and paired predictors. Do not bootstrap contacts as independent proteins.
Conditional percentile95 intervals; no p-values or universal error-control claim.
Retain the full 2 proteins x 2 models x 2 tasks family, alongside MD positive
control and every stratum. Exploratory conditional intervals, not multiplicity
adjusted confirmatory tests. A material MD contrast is not guaranteed: if its
interval cannot resolve positive gain, model-condition non-gain is inconclusive.
Report a model's gain even if the MD control is unresolved; do not discard trials.
No pooled field-wide model ranking or architecture-causation claim.

## Execution and failure policy
Use group four-GPU server, GPU0--3 concurrently. Per user instruction, resource
measurements are advisory; no idle/utilization admission or interference with
other jobs. Still enforce unique jobs, immutable assets, offline model inference,
correct runtime and independent verification. Native model input checks precede
scientific MD. Per MD hard limit24h, per model4h, technical smoke20min. Monitor
child alive/output every30s. A failed lane stops without retry/substitute seeds;
other independent lanes may continue. No scientific scoring until all required
branches complete. Any later repair needs diagnosis, preserved old receipts and
a separate version, never silent overwrite.

Full-gate statistical calibration is a separate CPU route with its own fixture
and protocol. This experiment does not calibrate L3/L4 or validate a drug outcome.
