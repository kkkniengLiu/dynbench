# Snapshot verification — 14 October 2026

The following checks were run against this snapshot before publication. These are
saved-data numerical and package-integrity checks, not new model generation, MD,
independent-cohort validation or a claim that every module was rerun.

| Check | Result |
|---|---|
| Input integrity | All 444 Source Data and 2,110 Supplementary Software files matched the SHA-256 manifest; archive CRC and every member hash checked |
| Safe preparation | Four unit tests passed; a second preparation verified the existing directory without overwriting it |
| Primary forecast summaries | 24 contrasts; 72 numerical interval checks; 100,000 bootstrap draws per contrast; 108 seed cells; 504 metric cells reproduced |
| Reference sensitivity | Nine known-answer tests passed; 566 source rows reproduced, including 492 reference-envelope decisions |
| JG1 saved decision trace | 1,344 metric rows and 192 units reconstructed from saved outputs |
| CE1 event definitions | Six unit tests passed, including exhaustive binary paths, smoothing, re-entry and origin weighting |
| A1/B3 independent replay | 11,952 A1 and 576 B3 cells reproduced from 238 source files; maximum absolute error 1.67e-16 |
| Input preservation | No Supplementary Software file changed during verification |

Environment: Python 3.12.14, NumPy 2.3.5 and pandas 3.0.1 on Windows. Numerical
jobs used one BLAS/OpenMP thread. Module instructions specify any additional
dependencies needed for other replays. No GPU or remote compute was used.

The A1/B3 replay was run from a disposable copy because its runner writes a receipt
in its working directory. JG1 and reference-sensitivity outputs were also written
outside the preserved input tree. Scientific non-passes and unsuccessful earlier
experiments remain in the snapshot; numerical reproduction does not turn them
into scientific successes.

For commands and module-specific scope, start with
[the reproduction entry](README.md) and
[the V35 map](Supplementary_Software/REPRODUCTION_MAP_V35.md).
