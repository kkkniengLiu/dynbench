# Applying the evaluation protocol

This guide accompanies the current manuscript and does not change a scorer, threshold or frozen experiment. Read `CLOCK_AND_VERSION_PRECEDENCE.md` before using archived entry points. The public v1.0.1 release and the manuscript-specific analyses are different snapshots.

## 1. Declare and verify the input task

- Unordered ensemble: ensemble/structure and applicable quality measurements; temporal task NA.
- Ordered trajectory: declare physical interval, coordinate unit, atom mapping, number of saved frames, continuous-run boundaries, and checkpoint/configuration.
- Current primary comparison: MDGen native 0.4 ns -> indices 0,5,...,245 from the first continuous 250-frame block. ConfRover/MD native 1 ns -> indices 0,2,...,98. All resulting windows contain 50 frames at 2 ns over 0–98 ns. Never concatenate runs to create additional events.
- BioKinema's evaluated 10-ns setting is checkpoint/configuration-specific. It is not a model-wide prohibition on finer outputs.

## 2. Choose a reference-supported measurement before candidate scoring

Keep representation, observables, reference-role allocation, controls, comparison family and calibration version fixed. Record the reference-to-floor separation and informative-test counts. NR denotes insufficient temporal support; it is distinct from a measured candidate failure.

For the original summary protocol, use the Methods class-specific calibration. The matched-window `replicate_standard_floor` result is a separately labelled sensitivity. Do not exchange these calibrations or restore historical mixed-clock rankings. Report metric-level results and L4 diagnostics as well as the optional combined pass.

## 3. Evaluate an independently specified prediction in parallel

Training MD selects residue pairs or state representation; reference MD estimates comparator probabilities; evaluation MD supplies outcomes. Rotate roles as specified, then average within protein before inference. Every technically valid ordered output is scored, including summary failures and NR settings.

Endpoint return and saved-frame persistence are binary events. Four-state prediction estimates the full outcome distribution and uses a different Brier range. Same binary starting-state membership is not same full starting conformation. Document horizon, origin selection, smoothing and support masks; do not interpret a prediction score as identifying a unique architecture mechanism.

## 4. Report information and sampling budgets

Give run count, frames, physical duration and additional reference/calibration inputs separately. The A1 one/two/three-run comparison holds the MD estimator fixed; it is not compute-matched. The B3 experiment holds protein identity, contacts and evaluation outcomes fixed while extending the reference prefix. Neither uses new generated structures in this revision.

Keep all pre-specified contrasts, technical failures and missing-score bounds. Reference-assisted calibration changes the predictor's available information and must remain separate from original output performance.

## 5. Numerical verification versus full scientific replication

The README gives CPU-only source-table and conditional-support checks. The portable A1/B3 binary-event replay is supplied in `../Source_Data/budget_reference_20260929/replay_primary.py`. These checks do not regenerate molecular coordinates, repeat MD, validate new biological applications or establish population generalization.

The synthetic known-process results calibrate individual readouts for their stated processes and stream lengths. They are not a calibrated error guarantee for the full protein-level gate. Model-selection benefit, full-state same-start predictive validation and BioKinema short-time checkpoint performance remain separate evidence questions.
