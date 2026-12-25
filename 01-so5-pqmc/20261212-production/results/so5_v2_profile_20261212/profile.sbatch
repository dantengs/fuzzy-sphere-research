#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --mem=4G
#SBATCH --time=01:40:00
set -euo pipefail
here=$1
old=$2
cd "$here"
export NUMBA_CACHE_DIR="$here/jit/$SLURM_JOB_ID" OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export PYTHONPATH="$old/release:$old/release/candidate" DQCP_V2_LAYER_LIB="$old/build/libdqcp_v2_layer.so"
exec /nfs/work/researcher/venv_dqcp_v2/bin/python -uB profile_chain.py "$here/full" "$old/release/full" "$SLURM_ARRAY_TASK_ID"
