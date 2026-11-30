#!/bin/bash
# Set-up of one extended stage-2 run on the MSU HPCC (MadGraph outputs, window patch, cards):  sbatch slurm_setup.sh RUN
#SBATCH --job-name=ext-setup
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=/mnt/scratch/filippo3/output/slurm-%x-%j.log

module load LHAPDF/6.5.4-GCC-12.3.0
source ~/.local/bin/env
export UV_PYTHON_PREFERENCE=only-managed   # uv's portable Python, not the module one (built for one CPU type)
cd "${SLURM_SUBMIT_DIR:?submit with sbatch from extended/}"      # extended/ (the submit scripts cd there)
uv run --with six python -W ignore 2_samples.py setup "$1"
