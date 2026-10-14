# Current manuscript: evidence-to-reproduction map

The manuscript calls the combined rule a **temporal-and-quality pass**. Archived
scorers and data retain their historical names (`realdyn`, post-gate kinetic pass).
This is a public-label change, not a new threshold or scoring version.

Use new output directories where the module accepts them. Paths below are relative to the
unpacked submission package, which contains both `Source_Data` and
`Supplementary_Software`. The modules provide saved-data replay; none of these
commands generates a new model trajectory or runs MD.

The A1/B3 portable replay writes `portable_replay_verification.json` inside its
input directory. Run it on a disposable copy of that complete module to retain
the original receipt; the scientific input arrays and source tables are not edited.

| Manuscript evidence | Authoritative inputs / results | Entry point and working directory | What it checks |
|---|---|---|---|
| Matched-time forecasts, order contrasts and seed decisions; Fig.3 and Fig.4a–c; Notes13–14 | `Source_Data` primary forecast and generation tables | In `Supplementary_Software`: `python verify_source_data.py --data ../Source_Data` | Saved primary aggregates and intervals, seed decisions; not regeneration |
| Initial-state support; Note21 / TableS17 | `Source_Data` conditional-support tables | From package root: `python Supplementary_Software/conditional_support/reproduce.py --source-data Source_Data --out support_replay_new` | Published support filtering and paired contrasts |
| Generation budgets and same-protein reference duration; Fig.4e,f; Notes22–23 / TablesS20–S21 | `Source_Data/budget_reference_20260929` | From package root: `python Source_Data/budget_reference_20260929/replay_primary.py` | Archived event scores; no simulation or secondary full-coordinate support replay |
| Added Fig.4 three-run equal averaging | `Source_Data/budget_reference_20260929/aggregation_diagnostic_v1/summary.csv`; `Fig4_equal_probability_comparator.csv` | Read saved decomposition and compare equal-probability loss with pooled loss against the same MD mean | Descriptive algebra/estimator comparison; no new uncertainty or model improvement claim |
| Shared starting geometry; ED8; Note25 / TableS23 | `Source_Data/A2_shared_start`; software `A2_shared_start/replay_bundle` | In `Supplementary_Software/A2_shared_start`: `python replay_bundle/score_package.py --root replay_bundle --out /path/to/new/a2_replay` | Frozen conditional scores and 10,000-resample intervals from common-grid inputs |
| Complete-rule counterexample; Fig.5d; Note26 / TablesS24–S25 | `Supplementary_Software/JG1_coordinate_pilot/summary.json`, saved reports; `Source_Data/JG1_joint_gate` | In `Supplementary_Software/JG1_coordinate_pilot`: `python trace_saved_decisions.py --out /path/to/new/jg1_trace` | 1,344 saved metric verdicts and 192 condition records; deterministic trace, not independent replication |
| Correct versus exchanged inputs; Note27 / TablesS26–S28 | `Source_Data/CE1_condition_exchange`; software `CE1_condition_exchange` | Follow `CE1_condition_exchange/README.md`; test with `python -B test_score_ce1.py`, then run `score_ce1.py` with the documented A/B input roots and a new output directory | Coordinate/contact reconstruction and frozen fixed-target condition-exchange scores |

## Version and scope checks

- The primary two-generator comparison uses 50 observations at 2-ns intervals,
  spanning 0–98 ns. Native-interval Table1 diagnostics are a separate contract.
- A1 increases generator samples against a fixed single-window MD estimator;
  it is not equal-compute scaling or simultaneous model-and-MD scaling.
- B3 keeps eight protein identities, contacts and scoring outcomes fixed. It
  estimates a reference-duration effect on event prediction, not the full
  reportability rule from the different Broad/Deep cohorts.
- A2/CE1 intervals are conditional on two proteins and their frozen supplied
  starts, contacts and branch roles. Contact pairs are not independent proteins.
- JG1 uses artificial coordinate-valued processes, not physical protein kinetics.
- A saved arithmetic check, a new simulation and an independent scientific
  validation are different operations. Follow each module's REPLAY_README.md
  or README.md for dependencies, inputs and exclusions.

The V30 editorial revision does not change these scientific inputs or rerun
inference. Figure rendering and label updates are separate from scientific replay.
