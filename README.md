# dynbench

**A metric-calibrated benchmark for protein conformational dynamics.** dynbench is a *measurement
protocol*, not a new model or metric: it reads every score against a **trivial floor** and a
**class-specific operational reference** (an i.i.d. equilibrium resample for the
equilibrium metrics; an Ornstein–Uhlenbeck operational reference for most kinetic metrics; a held-out real MD
replicate for the transition and mean-first-passage metrics). This reference is not a theoretical
maximum and a richer model may exceed it. dynbench also gates the kinetic verdict on
**physical validity**, and handles ensemble vs. trajectory models under an
**applicability-by-task** contract — so a low score is *classified* (saturated / no signal resolved by the class reference /
model-limited / model-fails) rather than merely reported.

Core result: a trivial i.i.d. resample of equilibrium frames attains near-perfect ensemble fidelity
(informative-pass 0.99) yet reproduces *none* of the temporal kinetics (realdyn 0.00), while a
held-out MD replicate (the oracle) reaches realdyn 0.95 — **ensemble fidelity is not dynamical
fidelity.**

## Install

```bash
pip install -r dynbench/requirements.txt   # scoring and publication-figure dependencies
```

## Score a model (one command)

A submission is a per-protein NumPy archive with CA coordinates `(T, L, 3)`, the reference
replicates, and an `ordered` flag (true = time-ordered trajectory, false = i.i.d. ensemble). Build
the reference side with `dynbench.adapters.atlas_reference` + `write_submission` (see
`dynbench/adapters.py` for the ~10-line model adapter template).

```bash
python -m dynbench.run --input_dir submissions/<model> --out <model>_report.json --n_modes 10
python -m dynbench.qc_model --report <model>_report.json --subs submissions/<model> \
    --name <model> --official frozen_board_v8/official_split.json --out qc/<model>_qc.json
```

To score on a machine that lacks the 7.8 GB ATLAS H5, build the ~40 MB CA reference bundle once
(on the machine that has `data.h5`) and use the bundle adapters:

```bash
python -m dynbench.scripts.make_ref_bundle --h5 data.h5 \
    --split frozen_board_v8/official_split.json --out ref_bundle_eval.npz
python dynbench/scripts/bioemu_to_submissions_bundle.py --bundle ref_bundle_eval.npz ...
```

## The layers and `realdyn`

| Layer | Question |
|---|---|
| L1 frame | is a single frame realistic? (saturated on short MD; a foil) |
| L2 ensemble | does the sample set match the equilibrium ensemble? |
| L3 kinetics | *(ordered only)* is the temporal process reproduced? |
| L4 validity | are the samples physically valid? (two-sided geometric guardrails) |

**realdyn** = fraction of proteins passing the majority of informative L3 metrics **and** L4-valid — a
Layer-4-gated kinetic pass rate. Ensemble (`ordered=false`) submissions are not-applicable on L3 by
contract (not scored zero).

## Frozen board (v8, prepared for deposition)

Thirteen model rows on one frozen 82-protein ATLAS split: four anchors
(`classical_md` replicate oracle, `tica_ou`, `msm_generative`, `iid_equilibrium` trivial floor),
four ensemble generators (`alphaflow`, `bioemu`, `p2dflow`, `str2str`), and four ordered-trajectory
generators plus BioKinema (`confrover`, `mdgen`, `marsfm`, `protdyn_dynamics`, `biokinema`).

- Split: `frozen_board_v8/official_split.json` (content-hash `c42f261e`, 82 ATLAS chains).
- Board + CIs: `frozen_board_v8/leaderboard_ci.json` (1000× protein bootstrap, seed 0).
- Matched-coverage recompute: `frozen_board_v8/matched_subset.json`
  (the five ordered deep models and four kinetic anchors on their shared 72 proteins).
  The active ATLAS overlap control is the post hoc MMseqs2 alignment audit; the earlier k-mer
  result is retained as version history.
- Content manifest: `frozen_board_v8/manifest.json` (per-file SHA-256, roster, coverage, scoring
  command, split id).
- Guardrail sweep: `frozen_board_v8/l4_guardrail_sweep.json` (Layer-4 status replayed across the
  guardrail constants; the frozen defaults reproduce all twelve Layer-4 rows exactly).
- Figures: `figures/` holds all five main and three Extended Data figures as PNG and SVG; the
  print formats (EPS, TIFF, PDF) ship in the Zenodo archive. `make_v4_figures.py` and
  `make_extra_figures.py` regenerate the data figures from the frozen board, and
  `make_fig1_hero_with_population.py` composes the complete four-panel Fig. 1 from the
  protein-level mechanism plate and the frozen 82-protein temporal-corruption audit.

`protdyn_dynamics` is retained as a formal QC-failing / Layer-4-gated row (n=74, 3/74 valid,
realdyn 0.014). The separate `protdyn_thermo` partial run remains supplementary only.
BioKinema is evaluated in verified intended-MSA mode (n=81, 81/81 Layer-4 valid, realdyn 0.062);
its preprint status and training-corpus overlap are recorded in the board manifest and audit files.

## Reproduce the robustness audits

```bash
python audits/realdyn_threshold_sweep.py    # majority-threshold {0.3..0.7} stability (invariant)
python audits/l4_guardrail_sweep.py         # Layer-4 guardrail-constant sweep (replays all 12 rows)
python audits/oracle_robustness.py          # leave-one-protein-out jackknife (max swing 0.014)
python dynbench/oracle_replicate_jackknife.py   # leave-one-replicate-out re-score (oracle moves 0.024)
python dynbench/oracle_decoupled_control.py     # decoupled-control check
python audits/failure_stratification.py     # failure stratification by protein property
```

## Citation

See `CITATION.cff`. The frozen board, CA reference bundle, external-dataset manifests and audit
records will be archived on Zenodo at publication (reserved DOI in the paper's Data availability
statement).

## License

MIT — see `LICENSE`.
