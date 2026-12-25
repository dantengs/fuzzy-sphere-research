#!/bin/bash
#SBATCH --job-name=dq9755pool
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=240
#SBATCH --hint=nomultithread
#SBATCH --mem=260G
#SBATCH --time=7-00:00:00
#SBATCH --no-requeue
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
export OPENBLAS_CORETYPE=Zen NPY_DISABLE_CPU_FEATURES=AVX512F PYTHONDONTWRITEBYTECODE=1
export POOL_SHA="$2"
exec /nfs/work/researcher/venv_dqcp_v2/bin/python -B -u worker.py "$1"
