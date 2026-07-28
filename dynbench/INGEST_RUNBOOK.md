# Per-model ingest runbook — every new row passes this BEFORE it enters Figure 1

Do NOT add a model with just a score. A row is admissible only with the full provenance bundle
below. Run these in order for each finished model `M` (submissions in `subs/M/`).

```bash
M=protdyn_dynamics            # example
SUBS=subs/$M
SCRATCH="C:/Users/lkn/AppData/Local/Temp/claude/.../scratchpad"   # where the freeze/CI helpers live

# 1. SCORE on the frozen split (one command, n_modes fixed)
python -m dynbench.run --input_dir "$SUBS" --out ${M}_report.json --n_modes 10

# 2. QC GATE — coverage / contract / Rg-bond-clash / L4 dist / collapse / failure_mode / SHA256
python -m dynbench.qc_model --report ${M}_report.json --subs "$SUBS" --name $M \
    --official official_split.json --out qc/${M}_qc.json
#    -> READ the card. If collapse/blow-up is flagged, audit units, residue mapping and checkpoint
#       provenance. Exclude only a confirmed pipeline fault; otherwise retain the formal QC-failing
#       row and let Layer 4 gate its kinetic credit.

# 3. FULL / CLEAN / MATCHED recompute (subset-bias defense)
python "$SCRATCH/bootstrap_ci.py"  classical_md:classical_md_report.json ... $M:${M}_report.json   # 95% CI all rows
python "$SCRATCH/matched_subset.py"                                                                  # recompute on min-coverage subset
#    clean-78 sensitivity: re-score on leakage_audit.json:clean_for_all if the row's verdict is borderline

# 4. ASSEMBLE + FREEZE a NEW version (never overwrite an earlier table)
python "$SCRATCH/make_figure1.py" <all model:report.json ...>
python "$SCRATCH/freeze_version.py" v2_plus_protdyn_p2dflow <all model names ...>
```

## Admission checklist (paste into the QC card review)
- [ ] `coverage`: n / 82 stated; if partial, `matched_subset.json` row present and cited
- [ ] `output_contract`: ordered_trajectory | unordered_ensemble (drives realdyn vs NA-by-task)
- [ ] `failure_mode`: one of CLEAN / KINETICS_FLOOR / GEOMETRY_INVALID / TOO_HOT_DIVERGED /
      TOO_COLD / NA_BY_TASK_kinetics / GEOMETRY_COLLAPSE / GEOMETRY_BLOWUP
- [ ] geometry: `n_collapsed` and `n_blowup` stated; any non-zero count has a provenance audit and
      is retained as model failure unless an independent pipeline fault is demonstrated
- [ ] CI: realdyn (or L2 for ensemble) reported with bootstrap 95% interval
- [ ] provenance: `report_sha256`, env, exact run command, seed, input fasta/submission hashes recorded
- [ ] full vs clean-78 vs matched-subset: any verdict that flips across these is flagged, not hidden

## Version log (append one line per freeze)
- `v1_baseline_bioemu_confrover` — split_id c42f261eb93b57fb — classical_md/tica_ou/msm_generative/iid_equilibrium/bioemu/confrover
- `v2_...` — (pending: + protdyn_dynamics / mdgen / af2_msa as each clears QC)

## Partial / supplement-only rows (NOT in main headline)
- **protdyn_thermo** — PARTIAL 50/82. CAP reason: giant-protein stall (~3.5 h/protein on the tail) + low marginal value (ensemble row; BioEmu/P2DFlow/AF2-MSA cover that axis) + GPU reallocation to protdyn_dynamics (2026-06-27). QC verdict: unordered_ensemble, failure_mode=GEOMETRY_INVALID (45/50 INVALID_GEOMETRY), L2 0.151, L4_valid 0.04, realdyn NA-by-task. **CAVEATS (do not treat as a confident finding):** (1) ProTDyn output is ref_L+2 residues; aligned by dropping one terminal residue at each end — assumption, not verified per protein; (2) ESM3 discrete-token decoding may produce imperfect CA geometry. → supplement table only, pending alignment + geometry verification. Report: protdyn_thermo_report.json; QC: qc/protdyn_thermo_qc.json.
- **p2dflow** — PARTIAL ~9.5/65, frozen (degraded to ~50 h ETA; GPU reallocated). Not yet scored. Submissions on cylab ~/P2DFlow/inference_outputs. Revisit later.
