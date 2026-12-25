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
R=$PWD/blindC-release
export PYTHONPATH="$R/src" PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
(cd "$R" && sha256sum --quiet -c freeze.sha256)
test "$(sha256sum "$R/freeze.sha256" | cut -d' ' -f1)" = 205eba3b739ad41c05334fb697cc9d3de072ff9795285b69dffebaa5433bd449
/scratch/researcher/venv_dqcp_v2/bin/python -B scale_replay.py "$PWD/data/scale1/n$2" "$R" "$PWD/runtime/libscipy_openblas64_-99b71e71.so"
