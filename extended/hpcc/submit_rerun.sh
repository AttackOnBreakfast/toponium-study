#!/bin/bash
# Rerun of the K-factors after a change in the reweighting (no new samples, no colour split): stage 4 K per run ->
# summaries; stage 5 tables (only the missing ones are computed) -> K' per run.
# Usage (from toponium_study_ext/extended):  CONSTRAINT=amd24 bash hpcc/submit_rerun.sh
set -e
cd /mnt/home/filippo3/MG5_aMC_v2_9_27/toponium_study_ext/extended
source ~/.local/bin/env
export UV_PYTHON_PREFERENCE=only-managed
CONS=""
[ -n "$CONSTRAINT" ] && CONS="--constraint=$CONSTRAINT"
PY="uv run --with six python -W ignore 2_samples.py"
for SCAN in 13TeV 8TeV; do
  ids=""
  for RUN in $($PY names $SCAN); do
    j=$(sbatch --parsable $CONS hpcc/slurm_kfactors.sh "$RUN"); ids="$ids:$j"
  done
  s=$(sbatch --parsable $CONS --dependency=afterok$ids hpcc/slurm_kfactors.sh summary $SCAN)
  echo "stage 4 $SCAN: kfactors ${ids#:}, summary $s"
done
for m in 170.00 171.25 172.50 173.75 175.00; do
  t=$(sbatch --parsable $CONS hpcc/slurm_stage5.sh tables $m)
  tag=mt$(echo $m | tr . p)
  a=$(sbatch --parsable $CONS --dependency=afterok:$t hpcc/slurm_stage5.sh kfactors ext_${tag}_13TeV)
  b=$(sbatch --parsable $CONS --dependency=afterok:$t hpcc/slurm_stage5.sh kfactors ext_${tag}_8TeV)
  echo "stage 5 m_t $m: tables $t, K' $a $b"
done
