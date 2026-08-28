#!/bin/bash
set -euo pipefail

SOURCE=/data/hdd/liukaining/lockbox36_model_eval_v1
TARGET=/mnt/sdb1/liukaining/lockbox36_model_eval_v1
KEY=/home/liukaining/.ssh/lockbox36_transfer_20260820
LOG="${SOURCE}/env_transfer.log"
EXIT="${SOURCE}/env_transfer.exit"

test -f "${KEY}"
rm -f "${EXIT}"
set +e
nice -n 15 ionice -c3 rsync -a --partial --bwlimit=50000 \
  -e "ssh -i ${KEY} -o IdentitiesOnly=yes -o StrictHostKeyChecking=no" \
  "${SOURCE}/envs/" \
  "liukaining@10.109.92.237:${TARGET}/envs/" > "${LOG}" 2>&1
status=$?
set -e
printf '%s\n' "${status}" > "${EXIT}"
exit "${status}"
