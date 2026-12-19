#!/bin/bash -l
# HBH task-farm worker: holds SLOTS cores, runs one SBSE run per core, and every 5 min calls farm.py tick, which
# classifies runs (collapsed / settled), advances bisections and starts queued runs. Before the walltime ends it
# stops its runs (they restart from their last checkpoint, at most 25 t lost) and resubmits itself while any
# campaign still has work. --dependency=singleton keeps a single worker alive at a time.
#
# Walltime 16 h so the job backfills; runs lose at most 25 t per requeue.
# Submit from $HBH_ROOT:   sbatch code/hpc_farm/worker.slurm
# Override the partition/account/cores at submit time, e.g.  sbatch -p cosma8-pauper -A dp128 -c 18 code/hpc_farm/worker.slurm
#SBATCH -J hbhfarm
#SBATCH -p cosma8-serial
#SBATCH -A dp128
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=18
#SBATCH --time=16:00:00
#SBATCH --signal=B:USR1@900
#SBATCH --dependency=singleton
#SBATCH -o logs/worker_%j.out

export HBH_ROOT=${HBH_ROOT:-/cosma8/data/dp128/dc-mark2/HBH}
cd $HBH_ROOT
source code/hpc_farm/modules.sh
FARM="python3 $HBH_ROOT/code/hpc_farm/farm.py"
SLOTS=${SLURM_CPUS_PER_TASK:-1}
echo "worker $SLURM_JOB_ID on $(hostname), $SLOTS slots, $(date)"

stop=0
trap 'stop=1; echo "USR1/TERM at $(date)"' USR1 TERM
$FARM reset
fails=0
while [ $stop = 0 ]; do
    if $FARM tick --slots $SLOTS >> logs/tick.log 2>&1; then fails=0; else fails=$((fails+1)); fi
    if [ $fails -ge 6 ]; then echo "tick failed 6 times in a row: see logs/tick.log"; break; fi
    if $FARM alldone; then echo "all campaigns done"; break; fi
    for i in $(seq 1 60); do sleep 5; [ $stop = 1 ] && break; done
done
$FARM stopall
$FARM status > logs/status_$SLURM_JOB_ID.txt 2>&1
if [ $fails -lt 6 ] && ! $FARM alldone; then
    echo "work left: resubmitting"
    sbatch -p $SLURM_JOB_PARTITION -A $SLURM_JOB_ACCOUNT -c $SLOTS $HBH_ROOT/code/hpc_farm/worker.slurm
fi
echo "worker $SLURM_JOB_ID exits $(date)"
