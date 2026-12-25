#!/bin/bash
#SBATCH -p normal
#SBATCH --constraint=epyc7j13
#SBATCH --hint=nomultithread
#SBATCH -N1
#SBATCH -n1
#SBATCH -c1
#SBATCH --mem=1G
#SBATCH --time=00:10:00
#SBATCH --output=%x-%j.out
set -euo pipefail
umask 077
cd "$SLURM_SUBMIT_DIR"
source /work/example/dqcp_dmrg/venv_block2/bin/activate
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
sha256sum -c --quiet analysis.sha256
hostname
date -Iseconds
python -Bu assess.py . reference.csv "$1" "$1"
sha256sum "$1"/* >"$1.sha256"
if [[ "$1" = check ]]; then
    cmp <(head -4 fit/calibration.json) <(head -4 check/calibration.json)
fi
echo "OK $1"
