#!/bin/bash
# MDGen forward-sim on ATLAS-82 eval set. Usage: bash run_mdgen_eval.sh <GPU_ID>
GPU=${1:-0}
source ~/software/miniconda3/etc/profile.d/conda.sh
conda activate mdgen
cd ~/mdgen
export CUDA_VISIBLE_DEVICES=$GPU
python sim_inference.py --sim_ckpt weights/atlas.ckpt \
  --data_dir data_atlas_eval --suffix _i40 \
  --split ~/mdgen/eval_smallfirst.csv \
  --num_frames 250 --num_rollouts 40 --xtc \
  --out_dir mdgen_out_eval > ~/mdgen/mdgen_eval.log 2>&1
