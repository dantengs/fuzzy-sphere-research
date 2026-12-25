#!/bin/bash
#SBATCH --job-name=ising-ground-raw-review-r2
#SBATCH --partition=normal
#SBATCH --constraint=epyc9755
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=01:00:00
set -eu
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
exec /nfs/work/researcher/ising_af_gk_v3_20261220_ops/runtime/bin/python -B -E -s /nfs/work/researcher/ising_ground_n5_20261220_r2/review_ground_raw.py /nfs/work/researcher/ising_ground_n5_20261220_r2/mc/results /nfs/work/researcher/ising_ground_n5_20261220_r2/ed/results /nfs/work/researcher/ising_ground_n5_20261220_r2/raw-review --comparison /nfs/work/researcher/ising_ground_n5_20261220_r2/comparison
