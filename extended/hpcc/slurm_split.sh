#!/bin/bash
# Stage 3 on the MSU HPCC: build the patched standalone (once) and the colour split f1 of the given g g samples.
#   sbatch hpcc/slurm_split.sh ../../output/ext_*/events/SM_win_gg_s*.npz
#SBATCH --job-name=ext-split
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=04:00:00
#SBATCH --output=/mnt/scratch/filippo3/output/slurm-%x-%j.log

module load LHAPDF/6.5.4-GCC-12.3.0          # also brings GCC (gfortran)
source ~/.local/bin/env
export UV_PYTHON_PREFERENCE=only-managed
cd "${SLURM_SUBMIT_DIR:?submit with sbatch from extended/}"      # extended/ (the submit scripts cd there)
uv run --with six python -W ignore 3_colour_split.py setup
uv run --with six python -W ignore 3_colour_split.py test
uv run --with six python -W ignore 3_colour_split.py split "$@"
