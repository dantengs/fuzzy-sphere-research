#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PYTHONPATH="$PWD/checked" NUMBA_CACHE_DIR="/tmp/ej9755_${USER}_${SLURM_JOB_ID}"
mkdir -p "$NUMBA_CACHE_DIR"
exec 9>merge.lock
flock -n 9
exec /nfs/work/researcher/venv_dqcp_v2/bin/python -B -u finish.py
