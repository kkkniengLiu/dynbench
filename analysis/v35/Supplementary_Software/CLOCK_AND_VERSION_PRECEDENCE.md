# Clock and evidence precedence for V15

- Current MDGen/ConfRover forecasts: 2 ns, 50 frames, timestamps 0–98 ns. MDGen: native 0.4 ns, indices 0,5,...,245 within the first continuous 250-frame block; ConfRover/reference: indices 0,2,...,98 at 1 ns. Never pool across rollout seams.
- Table 1 / Fig.3 / original authentic-frame controls: the 1-ns MD/ConfRover analysis is separate. MDGen has no 1-ns temporal estimate; its static ensemble score is retained. Do not restore old mixed-clock rankings or coordinate-repair narratives.
- SI Table S2 MDGen Rg/bond medians: historical time-pooled ATLAS-82 geometry only. ED1b matched-window QC uses Lockbox-36. These are not interchangeable cohorts/windows.
- Same-protein reference extension (B3): prefixes include both endpoints (101/201/501 frames at 2 ns). They are not the 50-frame candidate window. Its secondary support diagnostic uses 10 ns and length-adaptive representations/lags.
- Frozen historical manifests/scripts may retain invalidated clocks (including 0.05 or 0.01 ns). They are provenance, not executable defaults for current comparisons. Use verified time_grid and adapter contracts in the accompanying software and current Methods.
- Public release v1.0.1 is a historical resource. This local revision neither rewrites its records nor updates the external release. New analyses are accompanying Source Data / Supplementary Software.
- A1/B3 are completed post hoc analyses of exposed cohorts; their package's original manuscript_modified=false field records the 20260929 state. They are integrated here without new data generation or confirmation.
