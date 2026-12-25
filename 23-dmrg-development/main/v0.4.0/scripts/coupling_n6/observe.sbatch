#!/bin/bash
#SBATCH -p normal
#SBATCH --hint=nomultithread
#SBATCH -N1
#SBATCH -n1
#SBATCH --time=7-00:00:00
#SBATCH --output=logs/%x-%A-%a.out
set -euo pipefail
umask 077
ulimit -c 0
cd "$SLURM_SUBMIT_DIR"
v3="$PWD/../p0-dev/a11/v0.3.0"
v4="$PWD/../p0-dev/a11/v0.4.0"
source /work/example/dqcp_dmrg/venv_block2/bin/activate
export PYTHONPATH="$v4:$v3:$v3/tests" PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export OMP_PLACES=cores OMP_PROC_BIND=close OMP_WAIT_POLICY=PASSIVE MKL_DYNAMIC=FALSE OMP_DYNAMIC=FALSE
export TMPDIR="${SLURM_TMPDIR:-/tmp}"
sha256sum --quiet -c observe.sha256
if [[ "$1" = 10 ]];then sha256sum --quiet -c passed.sha256;fi
hostname
date -Iseconds
scontrol show job -o "$SLURM_JOB_ID" > "logs/$SLURM_JOB_ID.start"
python -Bu observe.py "$1" "$SLURM_ARRAY_TASK_ID"
date -Iseconds
echo "DONE $1"
