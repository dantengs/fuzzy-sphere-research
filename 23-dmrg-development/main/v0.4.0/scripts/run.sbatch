#!/bin/bash
#SBATCH --partition=normal
#SBATCH --constraint=epyc9755
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --hint=nomultithread
#SBATCH --cpus-per-task=16
#SBATCH --mem=10G
#SBATCH --output=job-%j.out
set -euo pipefail
umask 077
ulimit -c 0
v=/work/example/dqcp_dmrg/venv_block2
export PATH="$v/bin:$PATH" PYTHONPATH="$PWD:$PWD/../v0.3.0:$PWD/../v0.3.0/tests" PYTHONNOUSERSITE=1
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
export OMP_DYNAMIC=FALSE OMP_PROC_BIND=close OMP_PLACES=cores MKL_DYNAMIC=FALSE
export OMP_WAIT_POLICY=PASSIVE
sha256sum --quiet -c inputs.sha256
echo "$SLURM_JOB_ID $SLURM_JOB_NODELIST $SLURM_CPUS_PER_TASK $*"
exec python -Bu "$@"
