#!/bin/bash
# One extended stage-2 sample on the MSU HPCC:  sbatch slurm_one.sh RUN SAMPLE   (EXT_SMOKE=1 for 5000 events)
#SBATCH --job-name=ext-one
#SBATCH --cpus-per-task=16
#SBATCH --mem=16G
#SBATCH --time=03:00:00
#SBATCH --output=/mnt/scratch/filippo3/output/slurm-%x-%j.log

module load LHAPDF/6.5.4-GCC-12.3.0
source ~/.local/bin/env
export UV_PYTHON_PREFERENCE=only-managed
cd /mnt/home/filippo3/MG5_aMC_v2_9_27/toponium_study_ext/extended
uv run --with six python -W ignore 2_samples.py one "$1" "$2"
