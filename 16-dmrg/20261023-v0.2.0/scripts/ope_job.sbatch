#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --time=1-00:00:00
#SBATCH -o logs/%x-%j.out
#SBATCH -e logs/%x-%j.err
set -euo pipefail
CONFIG=$1
cd "${SLURM_SUBMIT_DIR:-$(pwd)}"
source "${FSDMRG_VENV:-$(pwd)/../venv_block2}/bin/activate"
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8} MKL_NUM_THREADS=1
N=$(python -c "import sys
try:
 import tomllib
except ModuleNotFoundError:
 import tomli as tomllib
print(tomllib.load(open('$CONFIG','rb'))['N'])")
REF=references/tcc_ope3_N${N}_named.csv; [ -f "$REF" ] || REF=""
python -u -m fsdmrg.ope "$CONFIG" "" $REF
