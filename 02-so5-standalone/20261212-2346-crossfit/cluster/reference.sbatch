#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --mem=4G
#SBATCH --time=00:15:00
set -euo pipefail
cd "$1"
sha256sum -c freeze.sha256 --quiet
export PYTHONPATH="$PWD/src" DQCP_V2_LAYER_LIB="$PWD/build/libdqcp_v2_layer.so"
export DQCP_V2_COMPUTE_LIB="$PWD/build/libdqcp_v2_compute.so"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 NUMBA_CACHE_DIR="$PWD/cache/$SLURM_JOB_ID"
export PYTHONDONTWRITEBYTECODE=1 DQCP_V2_TENSOR_MODE=guarded
py=${DQCP_PYTHON:-/nfs/work/researcher/venv_dqcp_v2/bin/python}
mode=(cpp python)
"$py" -B -u -m tests.golden "$2" src/configs/tiny.json src/configs/n8_probe.json --backend "${mode[$SLURM_ARRAY_TASK_ID]}"
