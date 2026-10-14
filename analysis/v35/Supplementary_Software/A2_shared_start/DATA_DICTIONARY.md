# A2 data dictionary and replay

Identifiers are frozen, not reassigned by performance. Branch IDs are
`protein/model/two-digit-draw`. Residue and contact indices are zero-based.
The two proteins are9KVU_1 and9V62_1; each has one supplied start and64 contacts.

## Inputs and provenance

- `assets/`: original v1protocol, prospective v2addendum, v2scorer and tests,
  event NPZs, original freeze receipt and production manifest.
- `export4/` and `export8/`: a unique partition of48source branches. Each branch
  has exact11-frame `common_ca_A.npy` (Å), `common_states.npy` (boolean), original
  `native_times_ns.npy`, and copied execution/verification records. Inventories
  link these compact exports to hashes of the full source coordinates and raw
  trajectories, which remain on the source servers and are not duplicated here.
- Event NPZ keys: `pairs[64,2]`, external `origin[64]`, historical
  `history_states[101,64]`, smoothed `history_occupancy[64]`, supplied
  `source_ca_A[L,3]` and initial pair distances.
- `input_assembly.json`: authoritative48branch selection, source paths/hosts,
  roles/seeds, file hashes and exact native-to-common frame indices.
- MD native2001frames at0.01ns; MDGen250frames at0.4ns; ConfRover100frames at1ns.
  Analysis uses0–20ns on an exact2ns grid. Model output is never re-timed or joined.

## Outcome definitions

For a fixed pair,1means the event succeeded, not necessarily that a contact is
present. Endpoint: the state atT equals the supplied initial contact/non-contact
state. Persistence: equality holds at every sampled2ns point throughT. Candidate
output frame0 is diagnostic only; it does not redefine the prediction origin.

`probability=(successes+0.5)/(draws+1)`; Brier=`mean((probability-outcome)^2)`.
Every mean weights64contacts and4held-out branches equally. Excess=model−MD.
Positive excess is worse than the finite-draw MD predictor, not a failure label.

## Tables

| File in scoring_v1 | Rows | Unit |
|---|---:|---|
| primary_20ns.csv |8| protein × model × task;4-draw primary estimate and conditional95% interval |
| all_horizons.csv |32| primary estimate at2/4/10/20ns |
| matched_budgets.csv |96| same cells at fixed prefixes1/2/4; no diagnostic intervals |
| heldout_branch_losses.csv |768| averaged over64contacts, per held-out branch/predictor/budget/target/horizon |
| per_contact_losses.csv |12,288| averaged over4held-out branches, per contact/predictor/budget/target/horizon |
| contact_probabilities.csv |12,288| probability for that exact contact/predictor/budget/target/horizon |
| draw_diagnostics.csv |64| second4model draws and all8model draws; same MD reference4 |
| baselines.csv |48| unchanged,0.5,historical-iid, separately for2proteins×2targets×4horizons |
| native_start_diagnostics.csv |48| first-frame mismatch indices/count and model coordinate RMSD; all included |
| all_branch_outcomes.csv |24,576|48branches×2tasks×4horizons×64contacts;binary outcomes |

Reference rows are intentionally repeated under each model comparison where they
share the same held-out branches. Do not count them as independent reference data.
Do not count contacts or horizons as biological replication. The bootstrap unit
is a whole future branch, not a contact or time origin.

## Reproducibility

Requires Python3.10+ andNumPy; the recorded execution usedPython3.10.20/NumPy1.26.4.
Inside a fresh copy of this package, run:

```text
python assets/test_same_start_score.py /absolute/new/test-output
python score_package.py --root /absolute/package --out /absolute/new/scoring-output
```

The packaged `known_answer_tests/receipt.json` is also verified by the scorer.
Output directories must not exist. The wrapper has no generation code or retry
policy. Replaying score_package compares independently reconstructed probabilities,
losses and all8×10,000bootstrap intervals before declaring numerical verification.
A replay should match scientific tables/raw-score hashes; runtime receipts vary.

`branch_runtime.csv` reports observed per-branch generation/verification seconds,
native span and20ns scored span. Hardware occupancy and generated lengths differ;
these timings are not a controlled cross-model speed benchmark.

Frozen original v1documents contain historical resource-admission instructions.
They are preserved for provenance; the user's later scheduling authorization
superseded those resource rules, not the scientific protocol.
