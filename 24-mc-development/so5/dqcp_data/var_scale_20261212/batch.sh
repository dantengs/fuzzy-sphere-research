#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export PYTHONPATH="$PWD/src"
export DQCP_SNAPSHOT=c6777ab
export DQCP_CONFIG_SHA256=$(sha256sum "n$1.json" | cut -c1-64)
exec /scratch/researcher/venv_dqcp_v2/bin/python -u work.py "$@"
