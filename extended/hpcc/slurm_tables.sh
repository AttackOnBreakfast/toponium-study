#!/bin/bash
# Stage 4 factor tables of one mass (4 widths x 2 colours, n = 120):  sbatch hpcc/slurm_tables.sh 172.5
#SBATCH --job-name=ext-tables
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=04:00:00
#SBATCH --output=/mnt/scratch/filippo3/output/slurm-%x-%j.log

source ~/.local/bin/env
export UV_PYTHON_PREFERENCE=only-managed
cd "${SLURM_SUBMIT_DIR:?submit with sbatch from extended/}"      # extended/ (the submit scripts cd there)
uv run python -W ignore 4_width_kfactors.py tables "$1"
