#!/bin/bash
set -euo pipefail

MODEL="${1:?usage: run_preflight_cell_4gpu_v5.sh MODEL GPU CANDIDATE}"
GPU="${2:?usage: run_preflight_cell_4gpu_v5.sh MODEL GPU CANDIDATE}"
CANDIDATE="${3:?usage: run_preflight_cell_4gpu_v5.sh MODEL GPU CANDIDATE}"
ROOT=/mnt/sdb1/liukaining/lockbox36_model_eval_v1

test -f "${ROOT}/deployment.complete.json"
case "${MODEL}" in
  confrover) ENV_NAME=confrover2; REPO=confrover ;;
  mdgen) ENV_NAME=mdgen; REPO=mdgen ;;
  biokinema) ENV_NAME=biokinema; REPO=biokinema ;;
  bioemu) ENV_NAME=bioemu; REPO=confrover ;;
  *) echo "unsupported model: ${MODEL}" >&2; exit 2 ;;
esac

STATUS_DIR="${ROOT}/preflight_status_v5"
mkdir -p "${STATUS_DIR}"
rm -f "${STATUS_DIR}/${MODEL}.exit"
export PATH="${ROOT}/runtime/envs/${ENV_NAME}/bin:${PATH}"
export PYTHONPATH="${ROOT}/runtime/repos/${REPO}:${PYTHONPATH:-}"
if [ "${MODEL}" = biokinema ]; then
  export CUDA_HOME=/usr/local/cuda-12.8
  export CUTLASS_PATH="${ROOT}/assets/confrover/cutlass"
  export BIOKINEMA_DATA_ROOT="${ROOT}/assets/biokinema/ccd_cache"
fi

set +e
"${ROOT}/runtime/envs/${ENV_NAME}/bin/python" "${ROOT}/contract/run_model_inference.py" \
  --model "${MODEL}" --candidate "${CANDIDATE}" --gpu "${GPU}" \
  --contract-root "${ROOT}/contract" --work-root "${ROOT}" \
  --repo "${ROOT}/runtime/repos/${REPO}" \
  --env-prefix "${ROOT}/runtime/envs/${ENV_NAME}" \
  --assets-root "${ROOT}/assets"
status=$?
set -e
printf '%s\n' "${status}" > "${STATUS_DIR}/${MODEL}.exit"
exit "${status}"
