#!/bin/bash
# Stage 4 K-factors of one run (needs its two samples, the gg f1 and the tables of its mass):
#   sbatch hpcc/slurm_kfactors.sh ext_mt172p50_13TeV      |  sbatch hpcc/slurm_kfactors.sh summary 13TeV
#SBATCH --job-name=ext-kfac
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=02:00:00
#SBATCH --output=/mnt/scratch/filippo3/output/slurm-%x-%j.log

source ~/.local/bin/env
export UV_PYTHON_PREFERENCE=only-managed
cd "${SLURM_SUBMIT_DIR:?submit with sbatch from extended/}"      # extended/ (the submit scripts cd there)
if [ "$1" = "summary" ]; then uv run python -W ignore 4_width_kfactors.py summary "$2"
else uv run python -W ignore 4_width_kfactors.py kfactors "$1"; fi
