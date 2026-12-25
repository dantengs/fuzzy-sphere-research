#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --mem=4G
#SBATCH --time=00:05:00
set -euo pipefail
cd "$1"
export PYTHONPATH="$PWD/src" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
sha256sum --quiet -c freeze.sha256
export DQCP_V2_LAYER_LIB=$PWD/../gold/build/libdqcp_v2_layer.so
export DQCP_V2_COMPUTE_LIB=$PWD/../gold/build/libdqcp_v2_compute.so
export DQCP_V2_TENSOR_MODE=guarded
trap 'rc=$?; echo "exit=$rc utc=$(date -u -Is)"' EXIT
"$DQCP_PYTHON" -B -u -m tests.replay "$2" "$3" "$4"
build/diag "$4/replay.bin" "$5"
