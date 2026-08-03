# New evidence audit, 2026-08-02

## Submission-facing conclusions

1. The fixed-resolution replicate-to-i.i.d. bracket is stable to replacing the
   class-specific temporal operational references with a held-out MD replicate.
2. Intermediate model pass rates are not reference-invariant. ConfRover changes
   materially, while MDGen does not. The public `realdyn` field must therefore be
   described as a contract-specific post-gate kinetic pass rate, not as a fraction
   of physical dynamics learned.
3. ConfRover on mdCATH-82 provides a bounded external model-level validation. It is
   above the i.i.d. floor and far below held-out MD, but one model does not establish
   architecture-wide generalisation.
4. Contract reportability is stable over 15 post hoc operational threshold pairs:
   ConfRover and MDGen are always resolved; BioKinema, ProTDyn and MarS-FM are never
   resolved.
5. The held-out angle audit is inconclusive for the two reportable model rows and
   is not promoted as Layer-4 validation.
6. A 16-class mapping of ten prior methods supports the narrow novelty claim that
   none combines a same-frame shuffle with calibration, task contracts and geometric
   gating. It does not support a claim that prior work ignored kinetics.

## Artifact map

- `replicate_reference_sensitivity/analysis.json`
- `mdcath_external_validation/analysis.json`
- `contract_reportability_grid_v8.json`
- `l4_heldout_angle/l4_heldout_angle_audit.json`
- `field_metric_shuffle_mapping.csv`
- `field_metric_shuffle_mapping.md`

`NEW_EVIDENCE_MANIFEST_20260802.json` records SHA-256 and byte size for these audit
outputs, their README files and the scripts used to generate or verify them.
