#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PYTHONPATH="$PWD/../source_8924d773"
exec /nfs/work/researcher/venv_dqcp_v2/bin/python -B -u check_main.py
