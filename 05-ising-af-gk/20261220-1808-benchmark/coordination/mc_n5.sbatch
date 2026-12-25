#!/bin/bash
#SBATCH --job-name=ising-mc5
#SBATCH --partition=normal
#SBATCH --constraint=epyc9755
#SBATCH --array=0-8
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=24:00:00
set -eu
umask 077
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
exec /nfs/work/researcher/ising_af_gk_v3_20261220_ops/runtime/bin/python -B -E -s "$1/benchmark.py" 5 "$2" --source 1e6bd982402fdf9d95c269e3924c095bbb377666 --point "$SLURM_ARRAY_TASK_ID"
