#!/usr/bin/env bash
set -euo pipefail

ROOT=/mnt/sdb1/liukaining/lockbox36_scoring_pbc_v2_runtime
PY=/home/liukaining/software/miniconda3/envs/md/bin/python
TEST="$ROOT/test_11GZ/reference_ca.complete.json"

while [[ ! -s "$TEST" ]]; do sleep 60; done
"$PY" - "$TEST" <<'PY'
import json, pathlib, sys
p = pathlib.Path(sys.argv[1])
d = json.loads(p.read_text())
assert d["schema_version"] == "lockbox36-reference-ca-partition-v2-pbc-whole"
assert d["candidates_verified"] == 1
assert all(s["bad_ca_bond_count"] == 0 for r in d["files"] for s in r["sources"].values())
assert all(s["reader_backend"] == "MDAnalysis" for r in d["files"] for s in r["sources"].values())
print("FOURGPU_PBC_BACKEND_VERIFIED")
PY

cd "$ROOT"
"$PY" extract_reference_ca_pbc_v2.py \
  --queue broad_queue.tsv --input-manifest input_manifest.json \
  --run-root /home/liukaining/lockbox36_v1/runs \
  --out "$ROOT/broad_4gpu" --target-ns 200 --expected-count 3 \
  --include-ids 11GZ_1,11WX_1,12TD_1 --workers 3

echo PBC_V2_4GPU_EXTRACTION_COMPLETE
