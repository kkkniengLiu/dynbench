#!/bin/bash
# usage: cr_run_cfg.sh <job_config_path> <gpu> <output_dir>
CFG=$1; GPU=$2; OUT=$3
source ~/software/miniconda3/etc/profile.d/conda.sh
conda activate confrover2
cd ~/ConfRover || exit 1
export CUDA_VISIBLE_DEVICES=$GPU
export XLA_PYTHON_CLIENT_PREALLOCATE=false
echo "[$(date +%H:%M:%S)] START cfg=$CFG gpu=$GPU out=$OUT"
confrover generate --job_config "$CFG" --output "$OUT" --model ConfRover-base-20M-v1.0 2>&1
echo "[$(date +%H:%M:%S)] EXIT $?  cfg=$CFG"
