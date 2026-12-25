#!/usr/bin/env bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --hint=nomultithread
#SBATCH --mem=12G
#SBATCH --time=04:00:00
set -euo pipefail
root=${1:?benchmark root}
export DQCP_V2_LAYER_LIB="$root/build/libdqcp_v2_layer.so" PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export NUMBA_CACHE_DIR="${TMPDIR:-/tmp}/dqcp_v2_rotate_${SLURM_JOB_ID}"
mkdir -p "$NUMBA_CACHE_DIR"
trap 'rm -rf -- "$NUMBA_CACHE_DIR"' EXIT
"${DQCP_V2_PYTHON:-/nfs/work/researcher/venv_dqcp_v2/bin/python}" -B "$root/core_rotation.py" "$root"
