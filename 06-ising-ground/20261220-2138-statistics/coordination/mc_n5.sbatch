#!/bin/bash
#SBATCH --job-name=ising-ground5-r2
#SBATCH --partition=normal
#SBATCH --constraint=epyc9755
#SBATCH --array=0-287%288
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=24:00:00
#SBATCH --output=/nfs/work/researcher/ising_ground_n5_20261220_r2/mc/logs/%A_%a.out
#SBATCH --error=/nfs/work/researcher/ising_ground_n5_20261220_r2/mc/logs/%A_%a.err
set -eu
umask 077
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 GOTO_NUM_THREADS=1
SRC=/nfs/work/researcher/ising_ground_n5_20261220_r2/mc/source
OUT=/nfs/work/researcher/ising_ground_n5_20261220_r2/mc/results
cd -- "$SRC"
exec /nfs/work/researcher/ising_af_gk_v3_20261220_ops/runtime/bin/python -B -E -s "$SRC/ground.py" "$SLURM_ARRAY_TASK_ID" "$OUT" --source fee053a99b2f94d134de9dda417a5c2642627e66
