#!/bin/bash
# All extended stage-2 samples of one energy on the MSU HPCC: per mass a setup job, then its two samples.
# Usage (from toponium_study_ext/extended, on a dev node):  bash hpcc/submit.sh 13TeV   |   bash hpcc/submit.sh 8TeV
#        QOS=scavenger bash hpcc/submit.sh 13TeV       the sample jobs in the scavenger QOS (preemptible, requeued)
#        CONSTRAINT=amd24 ...                          all jobs on nodes with that feature (as run 7: SIGILL elsewhere)
#        SKIP_SETUP=1 ...                              set-ups already done
set -e
SCAN=${1:-13TeV}
cd /mnt/home/filippo3/MG5_aMC_v2_9_27/toponium_study_ext/extended
# no module load here: only uv runs on the submitting node (the jobs load LHAPDF on their compute node;
# 2026-11-27 the dev nodes had lost /opt/software-current, the compute nodes had it)
source ~/.local/bin/env
export UV_PYTHON_PREFERENCE=only-managed
PY="uv run --with six python -W ignore 2_samples.py"
OPTS=""
[ -n "$QOS" ] && OPTS="--account=$QOS --qos=$QOS --requeue"
CONS=""
[ -n "$CONSTRAINT" ] && CONS="--constraint=$CONSTRAINT"
prev=""
for RUN in $($PY names "$SCAN"); do
  if [ -n "$SKIP_SETUP" ]; then s=""; DEP=""; else
    s=$(sbatch --parsable ${prev:+--dependency=afterok:$prev} $CONS hpcc/slurm_setup.sh "$RUN"); DEP="--dependency=afterok:$s"
  fi
  ids=""
  for NAME in $($PY list "$RUN"); do
    j=$(sbatch --parsable $OPTS $CONS $DEP hpcc/slurm_one.sh "$RUN" "$NAME"); ids="$ids $j"
  done
  prev=$s
  echo "$RUN: setup ${s:-skipped}, samples$ids"
done
