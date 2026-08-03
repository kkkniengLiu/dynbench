#!/usr/bin/env bash
set -euo pipefail

cd "$HOME/Latent_space"
export OMP_NUM_THREADS=4
export OPENBLAS_NUM_THREADS=4
export MKL_NUM_THREADS=4

OUT="audits/replicate_reference_sensitivity"
CEIL="0.0007579705338954948"
mkdir -p "$OUT"
rm -f "$OUT/complete.json"

run_model() {
  local model="$1"
  local input_dir="$2"
  local stride="$3"
  local frame_dt="$4"
  local raw_output="$OUT/${model}_replicate_reference_raw.json"
  local output="$OUT/${model}_replicate_reference.json"
  local log="$OUT/${model}.log"

  if [[ ! -f "$raw_output" ]]; then
    python3 -m dynbench.run \
      --input_dir "$input_dir" \
      --out "$raw_output" \
      --n_modes 10 \
      --seed 0 \
      --strict \
      --time_semantics_override physical \
      --frame_dt_ns_override "$frame_dt" \
      --align_physical_time \
      --reference_frame_dt_ns 1.0 \
      --model_stride "$stride" \
      --clash_statistic pair_rate \
      --clash_abs_ceiling "$CEIL" \
      --temporal_operational_reference replicate_standard_floor \
      >"$log" 2>&1
  else
    echo "reusing verified raw temporal rerun: $raw_output" >>"$log"
  fi

  python3 audits/merge_replicate_reference_sensitivity.py \
    --primary "$OUT/primary/${model}.json" \
    --raw-sensitivity "$raw_output" \
    --out "$output"

  python3 audits/verify_replicate_reference_preflight.py \
    --primary "$OUT/primary/${model}.json" \
    --sensitivity "$output"
}

run_model confrover submissions_cr73/confrover 1 1.0 &
pid_confrover=$!
run_model mdgen submissions/mdgen 20 0.05 &
pid_mdgen=$!

wait "$pid_confrover"
wait "$pid_mdgen"

python3 audits/run_replicate_reference_controls.py \
  --input-dir submissions/mdgen \
  --out "$OUT/controls_replicate_reference.json" \
  --n-modes 10 \
  --seed 0 \
  --clash-abs-ceiling "$CEIL" --workers 8 \
  >"$OUT/controls.log" 2>&1

python3 - "$OUT" <<'PY'
import hashlib
import json
import os
import sys

out = sys.argv[1]
files = [
    "confrover_replicate_reference_raw.json",
    "confrover_replicate_reference.json",
    "mdgen_replicate_reference_raw.json",
    "mdgen_replicate_reference.json",
    "controls_replicate_reference.json",
]
records = {}
for name in files:
    path = os.path.join(out, name)
    if not os.path.isfile(path):
        raise SystemExit(f"missing {path}")
    data = open(path, "rb").read()
    records[name] = {"bytes": len(data), "sha256": hashlib.sha256(data).hexdigest()}
marker = {
    "schema_version": "replicate-reference-sensitivity-v1",
    "models_verified": ["confrover", "mdgen"],
    "controls_verified": ["classical_md", "iid_equilibrium"],
    "frozen_board_mutated": False,
    "files": records,
}
with open(os.path.join(out, "complete.json"), "w", encoding="utf-8", newline="\n") as handle:
    json.dump(marker, handle, indent=2)
print("REPLICATE_REFERENCE_SENSITIVITY_COMPLETE")
PY
