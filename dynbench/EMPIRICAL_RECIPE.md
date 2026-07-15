# dynbench — empirical recipe (cluster): real models + split experiments

Goal: turn the tooling into the paper's evidence — score REAL generative models (AlphaFlow /
BioEmu / MDGen) against the baseline ladder on a frozen, leakage-controlled ATLAS test set.
Everything except generating model samples is CPU; sample generation needs the model + GPU.

## 0. Freeze the official split (leakage-controlled test set)

Sequence-identity clustering needs mmseqs2 (on the cluster). Write the ATLAS test sequences to
a FASTA, then:
```bash
mmseqs easy-cluster atlas_test.fasta clust tmp --min-seq-id 0.3 -c 0.8
# -> clust_cluster.tsv  (rep <TAB> member per line)
```
```python
from dynbench.adapters import load_mmseqs_clusters
from dynbench.leaderboard import freeze_official_split
import h5py
cmap = load_mmseqs_clusters("clust_cluster.tsv")
keys = list(h5py.File("data_external/atlas_mdgen_1ns/data.h5"))      # or atlas_test.csv names
freeze_official_split(keys, "official_split.json", cluster_map=cmap,
                      test_proteins=set(open_test_names()))           # protein-level holdout
# official_split.json carries a content-hash split_id (no timestamp) -> cite it in the paper.
```

## 1. Generate model samples (GPU, per model)

Run each model on the test proteins per its own README; collect outputs as PDB ensembles
(AlphaFlow/BioEmu emit PDB) or trajectories. One ensemble per protein.

### 1a. AlphaFlow-MD (first model) — concrete

**Leakage check FIRST (critical).** AlphaFlow-MD is finetuned on ATLAS, so only evaluate on
proteins it held out. Confirm our test set is a subset of AlphaFlow's test split:
```bash
# AlphaFlow ships splits/atlas_{train,val,test}.csv in its repo.
comm -23 <(cut -d, -f1 data_external/atlas_splits/atlas_test.csv | sort) \
         <(cut -d, -f1 alphaflow/splits/atlas_test.csv | sort)
# EMPTY output = our 82 ⊆ AlphaFlow test = no leakage. Any names printed = drop them (they were
# in AlphaFlow train/val); evaluate only on the intersection.
```
Weights (HuggingFace `bjing-mit/alphaflow`): `alphaflow_md_base_202402.pt` (or `_distilled_`).
Inference needs precomputed MSAs `{msa_dir}/{name}/a3m/{name}.a3m` (ColabFold via
`python -m scripts.mmseqs_query`). Then:
```bash
python predict.py --mode alphafold --input_csv test.csv --msa_dir msas \
    --weights alphaflow_md_base_202402.pt --samples 250 --outpdb af_out
# -> af_out/{name}.pdb  (multi-MODEL ensemble per protein)
```
**AlphaFlow is an ENSEMBLE generator** (i.i.d. samples, no time order) -> convert with
`ordered=False` (default in submission_from_pdb). L3 kinetics will read as absent — that is the
expected, thesis-supporting result (correct ensemble, no dynamics), placing AlphaFlow near
iid_equilibrium on the L2-L3 gap. Start with 5-10 proteins to confirm residue alignment before
the full set.

## 2. Convert to submissions (CPU, one .npz per protein per model)

```python
from dynbench.adapters import atlas_reference, submission_from_pdb
import os
H5 = "data_external/atlas_mdgen_1ns/data.h5"
for key in test_keys:
    reps, reps_bb = atlas_reference(H5, key, ca_index=1)               # canonical references
    os.makedirs("submissions/alphaflow", exist_ok=True)
    submission_from_pdb(f"submissions/alphaflow/{key}.npz",
                        f"alphaflow_out/{key}.pdb", reps, replicates_bb=reps_bb)
    # residue count/order MUST match the ATLAS reference; write_submission fails fast otherwise.
    # If numbering differs, slice the model to the reference residues before this step.
```
Repeat per model into `submissions/<model_name>/`.

## 3. Combined leaderboard = Figure 1 (CPU)

```bash
python -m dynbench.bench_run --h5 data_external/atlas_mdgen_1ns/data.h5 \
    --keys_file data_external/atlas_splits/atlas_test.csv \
    --submissions_root submissions --n_modes 10 --out_dir bench_out
```
-> `bench_out/leaderboard_full.json` + a table with each model row next to the baseline ladder
(classical_md / msm_generative / tica_ou / iid_equilibrium). Read each model's `realdyn`
(L4-gated kinetics) and the `L2-L3 gap`. The paper's claim is empirically made when a real model
sits near iid_equilibrium on L3 (high gap, low realdyn) despite passing L2.

## 4. Confidence + (optional) longer-MD positive control

- `dynbench.bootstrap.bootstrap_protein` for per-verdict stability + CI on headline proteins.
- mdCATH (5 temperatures, 5 replicates, longer trajectories) as a B-class positive control: with
  K=5 replicates the floor uses the 90th-percentile quantile automatically. Re-point
  `atlas_reference` at an mdCATH H5 (verify the atom14 slot order first) to test whether L3
  becomes informative (non-saturated) when the MD is longer — strengthens the "data-limited, not
  model-limited" argument.

## Notes
- L5 (experiment-linked NMR/crystallography) is out of scope — no paired data; document as a
  limitation, do not fabricate.
- `--bb_slots N,CA,C,O` enables L4 Ramachandran; verify the atom14 slot order for ATLAS first
  (it differs from the PTM LMDB). Omit if unsure (rama is skipped -> NA, the rest of L4 still runs).
