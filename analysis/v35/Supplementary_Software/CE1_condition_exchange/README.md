# CE1 reproduction

Run with Python 3.10+ and NumPy (execution: Python 3.10.20, NumPy 1.26.4):

```
python -B test_score_ce1.py
python -B score_ce1.py --a A --b B --out replay_new
```

The output directory must be new. The scorer replays all saved contact states
from common-time coordinates, checks frozen inputs and resamples branches.
`B/assets/PROTOCOL.md` is the prospective CE1 contract. `A` contains both A2
export batches. Original native-file paths in provenance receipts are historical;
these compact coordinates reproduce scoring, not MD/model generation. Export
and independent-verify scripts retain original execution paths as audit records.
No scientific input is regenerated. The old preparation failure remains in the
project audit and is not a scientific draw. No new holdout has been opened.
