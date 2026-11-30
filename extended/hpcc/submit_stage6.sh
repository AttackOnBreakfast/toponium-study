#!/bin/bash
# Stage 6: |R|^2 tables per mass (central models; all variations at 172.5) -> K' per run -> summaries.
# Needs stage 4's LO/NLO tables and stage 5's T tables (done). Usage (from extended/):
#   CONSTRAINT=amd24 bash hpcc/submit_stage6.sh
set -e
cd "$(dirname "$0")/.."                      # extended/, wherever the checkout is
CONS=""
[ -n "$CONSTRAINT" ] && CONS="--constraint=$CONSTRAINT"
i13=""; i8=""
for m in 170.00 171.25 172.50 173.75 175.00; do
  t=$(sbatch --parsable $CONS hpcc/slurm_stage6.sh tables $m)
  tag=mt$(echo $m | tr . p)
  a=$(sbatch --parsable $CONS --dependency=afterok:$t hpcc/slurm_stage6.sh kfactors ext_${tag}_13TeV); i13="$i13:$a"
  b=$(sbatch --parsable $CONS --dependency=afterok:$t hpcc/slurm_stage6.sh kfactors ext_${tag}_8TeV); i8="$i8:$b"
  echo "m_t $m: tables $t, K' $a $b"
done
echo "summaries $(sbatch --parsable $CONS --dependency=afterok$i13 hpcc/slurm_stage6.sh summary 13TeV)" \
     "$(sbatch --parsable $CONS --dependency=afterok$i8 hpcc/slurm_stage6.sh summary 8TeV)"
