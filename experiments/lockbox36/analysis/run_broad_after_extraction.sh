#!/usr/bin/env bash
set -euo pipefail

ROOT=/data/hdd/liukaining/lockbox36_scoring_v1
RUNTIME=$ROOT/runtime/Latent_space
PY=/home/liukaining/software/miniconda3/envs/confrover2/bin/python
BROAD8=$ROOT/references/broad_8gpu/reference_ca.complete.json

while [[ ! -f "$BROAD8" ]]; do
  sleep 60
done

# Broad no longer needs the raw MD disk. Resume the paused Deep extraction before
# starting CPU-only scoring so the two stages overlap without competing for HDD reads.
if [[ -f "$ROOT/deep_paused_pids.txt" ]]; then
  while read -r pid; do
    [[ -n "$pid" ]] && kill -CONT "$pid" 2>/dev/null || true
  done < <(tr ' ' '\n' < "$ROOT/deep_paused_pids.txt")
fi

cd "$RUNTIME"
rm -rf "$ROOT/assembled_broad" "$ROOT/scoring/broad_preflight"
"$PY" experiments/lockbox36/analysis/assemble_scoring_inputs.py \
  --phase broad \
  --input-manifest experiments/lockbox36/model_eval/frozen_inputs/input_manifest.json \
  --broad-markers \
    "$BROAD8" \
    "$ROOT/transfers/four_gpu/broad_4gpu/reference_ca.complete.json" \
  --model-marker "$ROOT/transfers/four_gpu/models/model_ca.complete.json" \
  --model-root "$ROOT/transfers/four_gpu/models" \
  --out "$ROOT/assembled_broad"

export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
"$PY" experiments/lockbox36/analysis/score_lockbox_broad.py \
  --inputs "$ROOT/assembled_broad" \
  --out "$ROOT/scoring/broad_preflight" \
  --contracts "$ROOT/contracts" \
  --workers 2 \
  --ids 27AH_1,11GZ_1

echo BROAD_ASSEMBLY_AND_PREFLIGHT_COMPLETE
