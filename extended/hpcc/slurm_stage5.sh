#!/bin/bash
# Stage 5 on the MSU HPCC:  sbatch hpcc/slurm_stage5.sh tables 172.5   |   sbatch hpcc/slurm_stage5.sh kfactors ext_mt172p50_13TeV
#SBATCH --job-name=ext-match
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=04:00:00
#SBATCH --output=/mnt/scratch/filippo3/output/slurm-%x-%j.log

source ~/.local/bin/env
export UV_PYTHON_PREFERENCE=only-managed
cd "${SLURM_SUBMIT_DIR:?submit with sbatch from extended/}"      # extended/ (the submit scripts cd there)
uv run python -W ignore 5_matching.py "$1" "$2"
