# JG1 saved-decision trace

This is an archived coordinate-valued process pilot, not a new protein experiment.
The original inputs, scorer, reports, run records and adverse outcomes are unchanged.

To audit saved metric values without recomputing trajectories or scores:

```sh
python trace_saved_decisions.py --out /path/to/new/jg1_trace
```

Python 3 standard library only. The source defaults to this directory. The output
directory must not exist. The script verifies 1,344 metric verdicts and 192 evaluated
condition records, retaining NA and all failed conditions. Compare the two CSVs and
summary JSON with `Source_Data/JG1_joint_gate` in the package. This is a deterministic
implementation check, not independent scientific replication.

`run.py`, `deploy.py`, and `supervise.py` are historical execution records; the saved
trace does not call them, access a server, generate coordinates or alter thresholds.
Passing this arithmetic trace does not make the summary rule sensitive to every
kinetic perturbation. All eight half-rate and all eight path-change examples pass at
250 frames under both comparator regimes; the manuscript reports this limitation.
