#!/bin/bash
# After all stage-2 samples are done: colour split of every g g sample -> K-factors of all 10 runs -> summaries.
# Usage (from toponium_study_ext/extended):  CONSTRAINT=amd24 bash hpcc/submit_analysis.sh
set -e
cd /mnt/home/filippo3/MG5_aMC_v2_9_27/toponium_study_ext/extended
source ~/.local/bin/env
export UV_PYTHON_PREFERENCE=only-managed
CONS=""
[ -n "$CONSTRAINT" ] && CONS="--constraint=$CONSTRAINT"
PY="uv run --with six python -W ignore 2_samples.py"
for SCAN in 13TeV 8TeV; do $PY check $SCAN; done
ls ../../output/ext_mt*/events/SM_win_gg_s*.npz > /dev/null        # fails if none
s=$(sbatch --parsable $CONS hpcc/slurm_split.sh ../../output/ext_mt*/events/SM_win_gg_s*.npz)
echo "split $s"
for SCAN in 13TeV 8TeV; do
  ids=""
  for RUN in $($PY names $SCAN); do
    j=$(sbatch --parsable $CONS --dependency=afterok:$s hpcc/slurm_kfactors.sh "$RUN"); ids="$ids:$j"
  done
  m=$(sbatch --parsable $CONS --dependency=afterok$ids hpcc/slurm_kfactors.sh summary $SCAN)
  echo "$SCAN: kfactors ${ids#:}, summary $m"
done
