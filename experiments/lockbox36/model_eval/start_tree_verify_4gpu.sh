#!/bin/bash
set -euo pipefail

ROOT=/mnt/sdb1/liukaining/lockbox36_model_eval_v1
LOG="${ROOT}/tree_verify.log"
EXIT="${ROOT}/tree_verify.exit"
rm -f "${EXIT}"
set +e
nice -n 15 ionice -c3 python3 "${ROOT}/tree_manifest.py" verify \
  --manifest "${ROOT}/staged_tree_manifest.json" \
  --target-root "${ROOT}" > "${LOG}" 2>&1
status=$?
set -e
printf '%s\n' "${status}" > "${EXIT}"
exit "${status}"
