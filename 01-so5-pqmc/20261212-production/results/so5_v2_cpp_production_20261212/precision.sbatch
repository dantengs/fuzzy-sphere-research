#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --mem=4G
#SBATCH --time=00:40:00
set -euo pipefail
export PYTHONPATH="$PWD/candidate"
export DQCP_V2_LAYER_LIB="$PWD/libdqcp_v2_layer.so" DQCP_V2_COMPUTE_LIB="$PWD/candidate/libdqcp_v2_compute.so"
export DQCP_V2_LAYER_BACKEND=cpp DQCP_V2_BRIDGE_QR=shared DQCP_V2_GREEN_QR=cached DQCP_V2_TENSOR_MODE=guarded
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export NUMBA_CACHE_DIR="$PWD/jit/$SLURM_JOB_ID" PYTHONDONTWRITEBYTECODE=1
cpu=$(awk '/Cpus_allowed_list:/{print $2}' /proc/self/status | cut -d, -f1 | cut -d- -f1)
exec taskset -c "$cpu" /nfs/work/researcher/venv_dqcp_v2/bin/python -uB "$1" "$2" "$SLURM_ARRAY_TASK_ID"
