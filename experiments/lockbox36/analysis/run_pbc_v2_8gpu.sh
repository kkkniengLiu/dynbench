#!/usr/bin/env bash
set -euo pipefail

ROOT=/data/hdd/liukaining/lockbox36_scoring_v1
RUNTIME="$ROOT/runtime/Latent_space"
PY=/home/liukaining/software/miniconda3/envs/confrover2/bin/python
EXTRACT="$RUNTIME/experiments/lockbox36/analysis/extract_reference_ca_pbc_v2.py"
QUEUE="$RUNTIME/experiments/lockbox36/model_eval/frozen_inputs/deep_queue.tsv"
INPUTS="$RUNTIME/experiments/lockbox36/model_eval/frozen_inputs/input_manifest.json"
BROAD="$ROOT/references_pbc_v2/broad_8gpu/reference_ca.complete.json"

while [[ ! -s "$BROAD" ]]; do sleep 60; done
"$PY" - "$BROAD" <<'PY'
import json, pathlib, sys
p = pathlib.Path(sys.argv[1])
d = json.loads(p.read_text())
assert d["schema_version"] == "lockbox36-reference-ca-partition-v2-pbc-whole"
assert d["candidates_verified"] == 33
assert all(s["bad_ca_bond_count"] == 0 for r in d["files"] for s in r["sources"].values())
print("BROAD33_PBC_VERIFIED")
PY

cd "$RUNTIME"
"$PY" "$EXTRACT" \
  --queue "$QUEUE" --input-manifest "$INPUTS" \
  --run-root /data/hdd/liukaining/lockbox36_deep_v1/runs \
  --out "$ROOT/references_pbc_v2/deep_8gpu" \
  --target-ns 1000 --expected-count 6 --workers 6

"$PY" "$EXTRACT" \
  --queue "$QUEUE" --input-manifest "$INPUTS" \
  --run-root /data/hdd/liukaining/lockbox36_deep_v1/imports/four_gpu \
  --out "$ROOT/references_pbc_v2/deep_4gpu_import" \
  --target-ns 1000 --expected-count 2 --workers 2

echo PBC_V2_8GPU_EXTRACTION_COMPLETE
