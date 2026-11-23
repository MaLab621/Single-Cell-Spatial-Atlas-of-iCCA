#!/bin/bash
# Example SLURM submission (published runs: NIH Biowulf, 1 NVIDIA K80 GPU,
# 200 GB RAM; ~5.8 h for the SDN model and ~8 h for the sSDN model).
#
#   sbatch --partition=gpu --gres=gpu:k80:1 --mem=200g --time=24:00:00 \
#          gat/run_gat_slurm.sh config/params_SDN.json
#
# Run from the repository root.
set -euo pipefail
PARAMS=${1:?usage: run_gat_slurm.sh <params.json>}
# module load cuDNN/8.2.1/CUDA-11.3     # site-specific
# conda activate sdn_gat                 # see environment/environment_gat.yml
python gat/gatconv.py "$PARAMS"
