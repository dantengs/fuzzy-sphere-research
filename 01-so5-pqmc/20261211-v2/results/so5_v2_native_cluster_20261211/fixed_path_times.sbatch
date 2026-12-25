#!/usr/bin/env bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --mem=3G
#SBATCH --time=01:00:00
set -euo pipefail
root=${1:?benchmark root}
export PYTHONPATH="$root/release/candidate" DQCP_V2_LAYER_LIB="$root/build/libdqcp_v2_layer.so"
export NUMBA_CACHE_DIR="${TMPDIR:-/tmp}/dqcp_v2_fixed_${SLURM_JOB_ID}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
mkdir -p "$NUMBA_CACHE_DIR"
trap 'rm -rf -- "$NUMBA_CACHE_DIR"' EXIT
${DQCP_V2_PYTHON:-/nfs/work/researcher/venv_dqcp_v2/bin/python} -B "$root/fixed_path_times.py" "$root" "$SLURM_ARRAY_TASK_ID"
