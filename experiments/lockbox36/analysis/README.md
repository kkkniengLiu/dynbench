# Lockbox-36 scientific scoring

This directory implements the frozen post-generation scoring chain. It does not alter
the MD trajectories or model outputs.

1. `extract_reference_ca.py` extracts 1-ns C-alpha arrays from completed Broad and Deep MD.
2. `prepare_model_ca.py` converts the sealed 144-cell model panel to C-alpha arrays while
   preserving BioKinema's four intended-MSA technical failures as missing cells.
3. `SCORING_IMPLEMENTATION_v1.json` fixes coordinate, time-support and sample-readout details
   before any Lockbox scientific metric is calculated.
4. `score_lockbox_broad.py` computes the sealed Broad score matrix; it re-hashes all assembled
   inputs and records the exact Dynbench source hashes used at run time.
5. `analyze_lockbox_broad.py` implements the frozen protein-level and crossed protein-by-floor-
   seed bootstrap, common-coverage model comparison, and 15-cell reportability grid.

`SCORING_FREEZE_v1.json` binds these entry points, the frozen contracts and the Dynbench core to
their pre-result SHA-256 values. Any later exploratory analysis must use a new schema and must not
replace this primary result.

Every stage is fail-closed and writes a SHA-256 manifest only after complete verification.
