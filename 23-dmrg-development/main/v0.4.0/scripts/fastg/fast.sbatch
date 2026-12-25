#!/bin/bash
#SBATCH -p normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --hint=nomultithread
#SBATCH --time=7-00:00:00
#SBATCH --output=logs/%x-%j.out
set -euo pipefail
umask 077
ulimit -c 0
cd "$SLURM_SUBMIT_DIR"
n=$1
phase=$2
role=$3
scontrol show job -o "$SLURM_JOB_ID" >"logs/$SLURM_JOB_ID.start"
source /work/example/dqcp_dmrg/venv_block2/bin/activate
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1
export PYTHONPATH="$PWD:$PWD/a11/v0.4.0:$PWD/a11/v0.3.0:$PWD/a11/v0.3.0/tests:$PWD/batch"
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK OMP_PLACES=cores OMP_PROC_BIND=close
export MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_DYNAMIC=FALSE MKL_DYNAMIC=FALSE OMP_WAIT_POLICY=PASSIVE
export TMPDIR="${SLURM_TMPDIR:-/tmp}"
hostname
date -Iseconds
sha256sum -c --quiet inputs.sha256
if [[ "$n" == 10 ]];then
    sha256sum -c --quiet small.sha256
fi
if [[ "$role" == report ]];then
    python -Bu timed.py report policy.py "$n" "$phase"
else
    python -Bu timed.py solve move.py "$n" "$phase" "$role"
fi
date -Iseconds
