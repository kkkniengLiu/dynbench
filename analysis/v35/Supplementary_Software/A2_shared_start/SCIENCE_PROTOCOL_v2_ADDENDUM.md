# Pre-outcome clarification: matched conditioning input versus native first frame

2026-09-29, BEFORE any model generation or productionMD in this pilot.
All event identities, seeds, branch roles, budgets, estimators and uncertainty
rules in SCIENCE_PROTOCOL_v1.md remain fixed. science_v1 event/TPR assets remain
valid. This addendum supersedes only the model-output initial-state rejection
rule; earlier v1 and its tests/receipts are preserved for traceability.

## Source evidence and reason

DeployedMDGen mdgen/wrapper.py inference composes sampled offsets with starting
rigids and returns frames_torsions_to_atom14 output. latent_model.py
forward_inference passes conditioning embeddings to the network; the inspected
path contains no hard copy of the supplied start into the output first frame.
ConfRover model/confrover.py generate code appends gt_feat atom14_gt_positions
as conditioning frames before autoregressive predictions.
This is code-based interface evidence; measured output differences remain
unknown until actual generation. Do not assert MDGen necessarily violates its
starting condition, only that exact copying has not been guaranteed by this path.

The scientific target is a prediction given the same supplied protein geometry.
If a model's first output departs from its condition, that is a native output
diagnostic, not a reason to discard the prediction, relabel its origin or
overwrite its first frame. Otherwise the experiment could condition inclusion
on model success. The imposed input, not the predicted first output, defines s0.

## Updated rules

- Verify identical declared conditioning inputs with the existing adapter hashes.
- Preserve model outputs unchanged. Audit first-frame CA RMSD/max displacement
  and selected-contact mismatch counts for every draw; report them separately.
- Candidate targets compare every future sampled state to the **external fixed
  source state**, irrespective of its native first-frame state. No replacement
  of frame0, no dropping contacts/draws, no own-frame0 relabelling.
- MDreference/evaluation branches must still match the source contact states
  atframe0; a mismatch indicates preparation/numerical boundary trouble and stops
  scientific scoring pending diagnosis. Both existing smoke initial frames pass.
- Label eventual inference as **shared protein-coordinate conditioning**.
  A stronger exact-output-start claim needs its own measured support.
- Rawmodel time-grid fidelity, finite coordinates, topology and completion checks
  remain required. No first-frame contact filter is added to L3/L4 or main scores.

This is a prospective correction based on source inspection, not a response to
unfavourable generated results. No new model outputs exist in this pilot yet.
