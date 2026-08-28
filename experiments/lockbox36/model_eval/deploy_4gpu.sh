#!/bin/bash
set -euo pipefail

ROOT="${1:?usage: deploy_4gpu.sh STAGING_ROOT}"
case "${ROOT}" in
  /mnt/sdb1/liukaining/lockbox36_model_eval_v1) ;;
  *) echo "refusing unexpected deployment root: ${ROOT}" >&2; exit 2 ;;
esac

ARCHIVES="${ROOT}/envs"
RUNTIME="${ROOT}/runtime"
mkdir -p "${RUNTIME}/envs" "${RUNTIME}/repos"

verify_archive() {
  local name="$1"
  local archive="${ARCHIVES}/${name}.tar.gz"
  local sidecar="${archive}.sha256"
  local expected actual
  expected=$(awk '{print $1}' "${sidecar}")
  actual=$(sha256sum "${archive}" | awk '{print $1}')
  [ "${actual}" = "${expected}" ] || { echo "archive hash mismatch: ${name}" >&2; exit 3; }
}

deploy_env() {
  local name="$1"
  local target="${RUNTIME}/envs/${name}"
  verify_archive "${name}"
  if [ ! -x "${target}/bin/python" ]; then
    local temporary="${target}.tmp.$$"
    rm -rf "${temporary}"
    mkdir -p "${temporary}"
    nice -n 15 ionice -c3 tar -xzf "${ARCHIVES}/${name}.tar.gz" -C "${temporary}"
    PATH="${temporary}/bin:${PATH}" "${temporary}/bin/conda-unpack"
    mv "${temporary}" "${target}"
  fi
  "${target}/bin/python" -c 'import sys; print(sys.executable)'
}

deploy_repo() {
  local archive_name="$1"
  local target_name="$2"
  local patch_name="${3:-}"
  local target="${RUNTIME}/repos/${target_name}"
  if [ ! -f "${target}/.lockbox_deployed" ]; then
    local temporary="${target}.tmp.$$"
    rm -rf "${temporary}"
    mkdir -p "${temporary}"
    tar -xzf "${ROOT}/repos/${archive_name}.git.tar.gz" -C "${temporary}"
    if [ -n "${patch_name}" ]; then
      patch -d "${temporary}" -p1 < "${ROOT}/provenance/${patch_name}.patch"
    fi
    printf '%s\n' "deployed" > "${temporary}/.lockbox_deployed"
    mv "${temporary}" "${target}"
  fi
}

for env_name in confrover2 mdgen biokinema bioemu; do
  deploy_env "${env_name}"
done
deploy_repo confrover confrover
deploy_repo mdgen mdgen mdgen
deploy_repo biokinema biokinema biokinema

"${RUNTIME}/envs/mdgen/bin/python" "${ROOT}/contract/prepare_model_inputs.py" \
  --manifest "${ROOT}/contract/frozen_inputs/input_manifest.json" \
  --frozen-root "${ROOT}/contract/frozen_inputs" \
  --out "${ROOT}/inputs" \
  --mdgen-repo "${RUNTIME}/repos/mdgen"

"${RUNTIME}/envs/mdgen/bin/python" "${ROOT}/contract/verify_contract.py" \
  --contract "${ROOT}/contract/MODEL_CONTRACT_v1.json" \
  --freeze-marker "${ROOT}/contract/MODEL_EVAL_FREEZE_v1.json" \
  --root "${ROOT}/contract"

"${RUNTIME}/envs/mdgen/bin/python" "${ROOT}/contract/verify_runtime.py" \
  --root "${ROOT}" \
  --contract "${ROOT}/contract/MODEL_CONTRACT_v1.json" \
  --out "${ROOT}/runtime_verification.json"

cat > "${ROOT}/deployment.complete.json" <<EOF
{"schema_version":"lockbox36-deployment-v1","environments":4,"repositories":3,"inputs":36,"runtime_verification":"runtime_verification.json","scientific_metrics_computed":false}
EOF
echo "DEPLOYMENT COMPLETE"
