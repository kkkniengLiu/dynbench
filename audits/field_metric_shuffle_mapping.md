# Field metric versus frame-order audit

This audit separates metrics that can survive a permutation of trajectory frames from
metrics that explicitly use temporal order. It is derived from the paper-level locators
already verified in Supplementary Note 1; it does not reanalyse the authors' raw data.

## Result

- Every surveyed method reports at least one order-invariant ensemble or structural
  observable.
- Three methods report an order-sensitive observable on proteins: ConfRover, ProTDyn and
  BioKinema. MDGen and MarS-FM report explicit kinetic tests on tetrapeptides rather than
  on their protein evaluations, and Timewarp evaluates peptides.
- None of the surveyed papers reports the controlled same-frame shuffle used by Dynbench.
  Therefore "should change" in the CSV is a measurement-property statement, not a claim
  that the original paper empirically ran or passed that control.

## Claim boundary

The mapping supports the narrower novelty claim that prior work did not combine a
same-frame temporal ablation with metric-specific reference calibration, task contracts
and geometric gating. It does not support the broader claim that prior work ignored
kinetics or physical quality.
