#!/bin/bash
# Stage 5: T tables per mass -> matched K' for the runs of that mass at 13 and 8 TeV.
# Usage (from toponium_study_ext/extended):  CONSTRAINT=amd24 bash hpcc/submit_stage5.sh
set -e
cd /mnt/home/filippo3/MG5_aMC_v2_9_27/toponium_study_ext/extended
CONS=""
[ -n "$CONSTRAINT" ] && CONS="--constraint=$CONSTRAINT"
for m in 170.00 171.25 172.50 173.75 175.00; do
  t=$(sbatch --parsable $CONS hpcc/slurm_stage5.sh tables $m)
  tag=mt$(echo $m | tr . p)
  a=$(sbatch --parsable $CONS --dependency=afterok:$t hpcc/slurm_stage5.sh kfactors ext_${tag}_13TeV)
  b=$(sbatch --parsable $CONS --dependency=afterok:$t hpcc/slurm_stage5.sh kfactors ext_${tag}_8TeV)
  echo "m_t $m: tables $t, K' $a $b"
done
