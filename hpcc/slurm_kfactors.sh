#!/bin/bash
# K-factors of one Stage 6 run on the MSU HPCC (kfactors CSVs, plots, kfactors_final/):  sbatch hpcc/slurm_kfactors.sh RUN
# or, after all five mass points of a scan:  sbatch hpcc/slurm_kfactors.sh mtscan [8TeV]   (K vs m_t summary; default 13TeV = run 7)
#SBATCH --job-name=topo-kfac
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=/mnt/scratch/filippo3/output/slurm-%x-%j.log

module load LHAPDF/6.5.4-GCC-12.3.0
source ~/.local/bin/env
export UV_PYTHON_PREFERENCE=only-managed   # uv's portable Python, not the module one (built for one CPU type)
cd "${SLURM_SUBMIT_DIR:?submit with sbatch from toponium_study/}"   # the study folder (submit_mtscan.sh cds there)
if [ "$1" = "mtscan" ]; then
  uv run --with six python -W ignore 6_tfactors.py mtscan "${2:-13TeV}"
else
  uv run --with six python -W ignore 6_tfactors.py kfactors "$1" && uv run --with six python -W ignore 6_tfactors.py export "$1"
fi
