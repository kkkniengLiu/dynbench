# V35 current manuscript reproduction entry

**Dynamical information does not establish predictive accuracy in protein conformational generators**

V35 adds two descriptive reference-sensitivity analyses to the V34 narrative.
The primary model forecasts, summary scores, frozen thresholds and figures are unchanged.
This supplement is a manuscript-specific snapshot, not public release v1.0.1.

## Current analysis map

The complete existing primary-forecast, conditional-support, A1/B3, A2, JG1 and
CE1 command map is retained in [REPRODUCTION_MAP_V30.md](REPRODUCTION_MAP_V30.md).
Those modules remain authoritative for their existing results. Historical version
names describe provenance, not a different current title or a new scoring policy.
Use the current `CLOCK_AND_VERSION_PRECEDENCE.md` when reading older reports.

| Evidence | Inputs | Current entry | Reproduction scope |
|---|---|---|---|
| Note 23 / Table S21: eight-protein omission sensitivity | `Source_Data/reference_sensitivity_20261014/b3_inputs` | Command below | Four original paired contrasts and 32 omission means |
| Note 28 / Table S29: independently fitted L4 reference envelopes | `Source_Data/reference_sensitivity_20261014/raw_metrics.csv` | Command below | 492 decisions, fold-specific global ceilings, all failed cases |

From the directory containing both unzipped supplements:

```sh
python -m pip install numpy
python Supplementary_Software/reference_sensitivity_20261014/reproduce.py --source-data Source_Data --out reference_sensitivity_replay_new
```

The output directory must not already exist. Inputs remain untouched. This command
runs nine known-answer tests, reproduces 566 table rows, and writes its verification
receipt into the new output directory. It requires no GPU and downloads no trajectories.

## Coordinate provenance and limits

The raw C-alpha metrics were computed from the existing 82-protein ATLAS submission
reference arrays (three 101-frame replicas each). Source Data includes the source-file
inventory, per-array hashes and extraction receipt. The extraction used the frozen
V34 `validity.py` and its dependencies; all 246 clash values exactly matched the
archived calibration. `extract_l4.py --source /path/to/submissions/mdgen --inventory`
then `extract_l4.py --source /path/to/submissions/mdgen` reproduces that export only
when those separately archived coordinate files are supplied. Copy the extraction
script, frozen_code, PLAN.md and archived_clash_calibration.json into a fresh working
directory first. The latter two are supplied with the Source Data. The archive path
name identifies its container; no MDGen candidate coordinates enter this sensitivity.

The portable command replays saved metrics, not coordinates or simulations. The
three L4 folds reuse 82 proteins. B3 still contains eight proteins; omission ranges
are not confidence intervals. Reference acceptance does not certify model dynamics.
No new cohort was opened, and no original model label was replaced.
