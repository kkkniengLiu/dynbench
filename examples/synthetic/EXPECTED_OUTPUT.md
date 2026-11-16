# 🎉 What a successful run looks like

With Python 3.10, NumPy 1.26.4 and SciPy 1.15.3, the final console table is:

```text
Synthetic demonstration (lower scores are better):
arm        pair W1 (A)    endpoint Brier    persistence Brier
ordered        0.048302          0.052090             0.055810
shuffled       0.048302          0.071268             0.101854
Checks: PASS
```

See the identical W1 scores? That's the first thing to look for. 👀 Every frame is still there; only its place in the sequence has changed.

These are raw scores from the v1.1.0 CA37 evaluator. Pair-distance W1 is averaged over residue pairs and the three reference roles; Brier scores average the component's four horizons and three roles. Each arm uses the same three reference trajectories. The candidate has 50 frames and eight analytical points. The shuffled candidate is an exact permutation, not a fresh resample.

The ensemble distance is unchanged because shuffling preserves every frame. The temporal event scores change because transitions and persistence depend on order. These particular synthetic event scores increase after shuffling; this is not a universal claim for every dataset or metric.

The generator uses seeds 101 for the candidate and 201–203 for the three references. The permutation seed is 20261116. Contact pairs are fixed before scoring. The assigned 2 ns grid exercises the frozen input interface only; these arrays have no experimentally or computationally established molecular clock.

`summary.json` checks exact frame preservation, W1 invariance within 1e-12, a change in persistence Brier greater than 1e-8, and absence of primitive exceptions. The complete `result.json` retains all 37 fields per role, including eight unavailable order/multistate fields whose registered labels are absent. Missing external MDGen/ConfRover controls remain null. Do not replace those nulls with zeros.

Runtime seconds and receipts may vary between machines. Small floating-point differences can occur across numerical platforms. This example does not test model quality, claim biological validity, reproduce the manuscript's aggregate pass rates, or produce calibrated verdicts.
