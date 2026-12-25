#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --mem=4G
#SBATCH --time=00:10:00
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
sizes=(8 12)
idx=$SLURM_ARRAY_TASK_ID
case="N${sizes[$((idx%2))]}_r$((idx/2))"
exec /nfs/work/researcher/venv_dqcp_v2/bin/python -uB verify_compute.py --out full --repeat releasecheck --case "$case"
