# dynbench — a learnability benchmark for protein conformational dynamics

dynbench scores a conformational generator's output against a real-MD reference on four layers and
returns a **per-protein verdict**, not just a number. Each Layer-1–3 metric is read against a
**trivial floor**, a **class-specific operational reference** and a **replicate-derived noise
floor**. The operational reference is not a theoretical maximum; a richer model may exceed it.
The protocol classifies a result as saturated, unresolved by the reference, model-limited or
model-failing rather than leaving a bare score ambiguous.

The headline column is **`realdyn`** = L4-gated real-dynamics pass rate: a protein counts only if the
model passes the majority of its informative L3 kinetic metrics **and** is physically valid (L4).
Unordered ensemble models are **NA-by-task** on kinetics (not failed).

## Submit a model in 3 steps

### 1. Produce CA coordinates per protein
For each test protein, generate your samples as `(T, L, 3)` CA coordinates **in the reference
residue order** — `T` ordered frames for a trajectory model, or `T` i.i.d. samples for an ensemble
model.

### 2. Write a contract-valid submission `.npz`
```python
from dynbench.adapters import atlas_reference, write_submission
reps = atlas_reference(key)                    # list of reference replicate CA arrays
write_submission(f"submissions/<model>/{key}.npz", model_ca, reps,
                 ordered=True)                 # True=trajectory, False=ensemble
```
`write_submission` **fails fast** on malformed arrays, residue-count mismatch and non-finite
coordinates. It records collapsed or blown-up geometry (median Rg < 0.5× or > 2× reference) as
QC metadata but retains both for scoring; exclusion requires independent evidence of a pipeline
fault.

**Submission schema** (`.npz` keys):
| key | shape | meaning |
|---|---|---|
| `model_ca` | (T, L, 3) | your samples, CA only, Å |
| `ref_ca` | (Tr, L, 3) | reference replicate 0 (filled by the adapter) |
| `rep_i` | (Tr, L, 3) | reference replicate i (i = 0..R-1) |
| `ordered` | bool | True=time-ordered trajectory, False=ensemble |
| `model_bb` / `rep_bb_i` | (T, L, ≥4, 3) | *optional* backbone for extended L4 |
| `writer_rg_ratio` | scalar | model/reference median Rg QC diagnostic |
| `writer_geometry_flag` | scalar string | `OK`, `COLLAPSED_RG` or `BLOWUP_RG`; not a verdict |

Adapters for common formats are provided: `pdb_ensemble_to_ca` (multi-MODEL PDB or a dir of PDBs),
`submission_from_pdb`. See `dynbench/scripts/*_to_submissions*.py` for AlphaFlow / BioEmu / ConfRover
/ MDGen / ProTDyn / P2DFlow / AF2-MSA reference adapters (the **adapter registry**).

### 3. Score with one command
```bash
python -m dynbench.run --input_dir submissions/<model> --out <model>_report.json --n_modes 10
```
Then assemble / compare on the frozen split:
```bash
python -m dynbench.qc_model --report <model>_report.json --subs submissions/<model> \
    --name <model> --official official_split.json      # per-model QC gate (coverage/contract/geom/L4/hash)
```

## Official split & reproducibility
- **`official_split.json`** — frozen ATLAS-82 split, content-hash `split_id` (no timestamp,
  reproducible), sequence-identity clustering with a no-leakage assertion. Publish the key lists;
  withhold the eval trajectories so the leaderboard is the arbiter.
- **`leakage_audit.json`** — coarse sequence-overlap screen (exact + k-mer Jaccard).
  The ATLAS-trained proxy flags 4/82 high-overlap candidates → a **clean-78** subset is provided for
  sensitivity.
- **`leaderboard_ci.json`** — protein-level bootstrap (1000×) 95% CIs for every headline number.
- **`matched_subset.json`** — recompute on any partial-coverage model's exact protein set
  (apples-to-apples; defuses subset bias).
- **`figure1_frozen_<ver>/manifest.json`** — every release is content-addressed (per-file SHA256 +
  scoring command + split_id + model roster), so adding a model batch makes a new `vN` and never
  overwrites an earlier table.

## The five layers
| layer | question | verdicts |
|---|---|---|
| L1 frame | is a single frame realistic? (foil) | SATURATED on short MD |
| L2 ensemble | does the sample set match the equilibrium ensemble? | ok / saturated |
| L3 kinetics | (ordered only) does it reproduce the *temporal* process? | ok / saturated / absent(NA) |
| L4 validity | is it physically valid? (CA Rg/bond/clash; backbone optional) | VALID / INVALID_GEOMETRY / TOO_COLD / TOO_HOT |
| realdyn | L4-gated L3 | the headline |

## Data access
ATLAS reference trajectories are public (https://www.dsimb.inserm.fr/ATLAS). The benchmark ships the
CA reference bundle (`ref_bundle_eval.npz`, ~40 MB) needed to score submissions without the full
trajectory archive. PTM-MD positive-control data is available on request.

## Release checklist (maintainers)
- [ ] Zenodo/OSF DOI for `official_split.json` + `ref_bundle_eval.npz` + each `figure1_frozen_<ver>/`
- [ ] GitHub release tag matching each leaderboard version
- [ ] per-model command + seed + env + input-hash recorded in the QC card (already emitted by `qc_model`)
