#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --mem=4G
#SBATCH --time=01:15:00
set -euo pipefail
cd "$1"
old=$2
export NUMBA_CACHE_DIR="$1/jit/$SLURM_JOB_ID" OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export PYTHONPATH="$old/release:$old/release/candidate" DQCP_V2_LAYER_LIB="$old/build/libdqcp_v2_layer.so"
export DQCP_V2_LAYER_BACKEND=cpp DQCP_V2_BRIDGE_QR=shared DQCP_V2_GREEN_QR=cached
exec /nfs/work/researcher/venv_dqcp_v2/bin/python -uB "$3" "$old" "$SLURM_ARRAY_TASK_ID"
