#!/bin/bash
set -euo pipefail

ROOT=/mnt/sdb1/liukaining/lockbox36_model_eval_v1
LOG="${ROOT}/deploy.log"
EXIT="${ROOT}/deploy.exit"
rm -f "${EXIT}"
set +e
nice -n 15 ionice -c3 bash "${ROOT}/deploy_4gpu.sh" "${ROOT}" > "${LOG}" 2>&1
status=$?
set -e
printf '%s\n' "${status}" > "${EXIT}"
exit "${status}"
