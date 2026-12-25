#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
cd "$(dirname "$0")/.."
/nfs/work/researcher/dqcp_dmrg/venv_block2/bin/python -B -m unittest discover -s so5_sphere_qmc -t . -v
