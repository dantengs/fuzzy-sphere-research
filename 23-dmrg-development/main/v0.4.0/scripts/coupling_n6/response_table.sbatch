#!/bin/bash
#SBATCH -p normal
#SBATCH --constraint=epyc7j13
#SBATCH --hint=nomultithread
#SBATCH -N1
#SBATCH -n1
#SBATCH -c1
#SBATCH --mem=1G
#SBATCH --time=00:10:00
#SBATCH --output=table-%j.out
set -euo pipefail
umask 077
cd "$SLURM_SUBMIT_DIR"
source /work/example/dqcp_dmrg/venv_block2/bin/activate
export PYTHONPATH="$PWD/../n10-jt-01" PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
hostname
date -Iseconds
sha256sum --quiet -c table.sha256
python -Bu response_table.py
date -Iseconds
