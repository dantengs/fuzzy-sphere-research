#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PYTHONPATH="$PWD" NUMBA_CACHE_DIR="/tmp/ej9755_${USER}_${SLURM_JOB_ID}"
mkdir -p "$NUMBA_CACHE_DIR"
py=/nfs/work/researcher/venv_dqcp_v2/bin/python
"$py" -B -u -m dqcp_v2.cluster_stage1_campaign --mode warmup-jit
exec "$py" -B -u ../recovery9755/migrate.py run "$1"
