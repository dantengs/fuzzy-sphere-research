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
R=$PWD/scaleCheck12-release
export PYTHONPATH="$R/src" PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
(cd "$R" && sha256sum --quiet -c freeze.sha256)
test "$(sha256sum "$R/freeze.sha256" | cut -d' ' -f1)" = 3ba13c1f31e068acd16b3a83298fdb9d08f2e8710d307c2c52c355c27b9b5acd
/scratch/researcher/venv_dqcp_v2/bin/python -B scale_spot.py "$PWD/data/scale1/n$2" "$R" "$PWD/runtime/libscipy_openblas64_-99b71e71.so"
