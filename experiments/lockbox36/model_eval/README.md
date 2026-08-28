# Lockbox-36 model evaluation

This directory isolates model inference from the reference-MD campaign. Model
generation uses only the frozen candidate identities, sequences and starting
structures. Reference trajectories, temporal metrics and scientific outcomes
must not be opened by an inference worker.

The execution order is fail-closed:

1. `build_input_manifest.py` verifies the 36 frozen structures against the
   frozen selection and writes their content hashes.
2. `verify_contract.py` verifies the selection, queue, input and model-asset
   identities. Inference is forbidden unless it prints `CONTRACT VERIFIED`.
3. A single preselected technical case (`27AH_1`) is run with the frozen
   command. Only file presence, frame count, residue count, finite coordinates
   and provenance hashes may be inspected.
4. The same command is applied to all 36 proteins. Failures are retained; model
   parameters are not changed in response to outcomes.
5. Outputs are sealed by SHA-256 before any reference scoring begins.

The four roles are fixed before inference:

- ConfRover and MDGen are the primary ordered generators.
- BioKinema is a secondary intended-MSA contract audit.
- BioEmu is an unordered ensemble-only applicability control and is NA by task
  for temporal endpoints.

`MODEL_CONTRACT_v1.json` freezes inference identities and failure handling. It
does not change the original Lockbox MD protocol or the existing v8 board.

Model-specific inputs are derived again on the execution host so that the
ConfRover job files contain valid host-local absolute paths. BioKinema stores
its query-matched A3M under each sealed candidate output; technical acceptance
requires both exact query identity and MSA depth greater than one.
