#!/bin/bash
#SBATCH --job-name=ising-pqmc5
#SBATCH --partition=normal
#SBATCH --constraint=epyc9755
#SBATCH --array=0-215%96
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=24:00:00
set -eu
umask 077
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
exec /nfs/work/researcher/ising_af_gk_v3_20261220_ops/runtime/bin/python -B -E -s "$1/pqmc.py" "$SLURM_ARRAY_TASK_ID" "$2" --source "$3"
