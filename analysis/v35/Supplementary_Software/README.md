# Current manuscript entry points

Read [REPRODUCTION_MAP_V35.md](REPRODUCTION_MAP_V35.md) first for the current evidence-to-command map. Historical scorer fields are unchanged; the manuscript calls the joint rule a temporal-and-quality pass. V30's map remains an archived module index.

# Dynbench analysis supplement

This V35 package accompanies **Dynamical information does not establish predictive accuracy in protein conformational generators**. It extends the manuscript-specific supplementary snapshot; it does not rename or replace the public v1.0.1 release.

For the current recommended sequence of checks and the distinction between default summary calibration and matched-window sensitivity, begin with `EVALUATION_GUIDE.md`. This documentation addition does not change any scoring code or frozen threshold.

## Lightweight numerical reproduction

Unzip Source_Data.zip beside this folder. Run:

```
python -m pip install numpy pandas
python verify_source_data.py --data ../Source_Data
```

This independently reconstructs all 24 primary point estimates and 100,000-draw paired-protein bootstrap intervals, the 108 MDGen repeated-generation decisions and the 504 temporal metric cells. It does not require GPU resources or download data. It does not rerun molecular simulations.

## Analysis implementation

## Conditional-support reproduction

From the parent directory containing both unpacked supplements, run:

```
python Supplementary_Software/conditional_support/reproduce.py --source-data Source_Data --out support_reproduction
```

This CPU-only workflow uses supplied binary contact trajectories, reproduces the original 436 protein-level candidate/reference scores, checks all 36,624 role-score rows, and reconstructs the support-stratified estimates and 16 simultaneous bootstrap intervals. It does not regenerate molecular coordinates. The two support thresholds were frozen before this additional calculation, on previously examined cohorts; this is a post-hoc diagnostic, not an independent confirmatory cohort. Thresholding changes the scored event population and does not equalize effective sample counts or isolate transition-law error.

## Analysis implementation details

`repository/` preserves the relative paths of the core Dynbench Python modules and selected computation/verification scripts. It contains no SSH controller, credentials, model weights or unpublished private sequence upload client. The entry points in `audits/time_contract_20260918/` perform common-time contact scoring. `audits/paper_results_20260918/` contains seed scoring, known-process controls, aggregation and independent verification. Production entry points retain their recorded input-directory conventions; a full trajectory-level replay requires the separately archived trajectory inputs and path adaptation. Do not treat completion of the lightweight source-table check as reproduction of all model generation or MD.

The common model comparison uses 50 frames at 2 ns (0–98 ns); MDGen's native interval is 0.4 ns. State and contact losses have different scales and are not pooled. Missing outputs remain missing. A summary-test pass is not a prediction-accuracy certificate.

The manuscript's existing public code release is v1.0.1; this supplementary code is the manuscript-specific analysis snapshot, not a claim that the public tag contains every later analysis. Core code retains its original licence.

## V15 sampling-budget and paired reference-length evidence

See `budget_reference_20260929/` for Notes 22–23, all planned contrasts, missing outcomes, descriptive decomposition and independent replay. Historical snapshots are retained; current interpretation and clock precedence are specified in `CLOCK_AND_VERSION_PRECEDENCE.md`.
