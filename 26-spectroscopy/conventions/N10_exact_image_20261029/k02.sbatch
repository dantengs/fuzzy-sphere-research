#!/bin/bash
# N=10 K02: coherent full-image of 4 projected modes. Runs only if P0 passed (afterok + P0_PASS marker).
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --nodelist=epyc7j13-256-0
#SBATCH --mem=220G
#SBATCH --time=12:00:00
#SBATCH --job-name=N10_K02
#SBATCH --chdir=/nfs/work/researcher/review/N10_exact_image_20261029
#SBATCH --output=/nfs/work/researcher/review/N10_exact_image_20261029/slurm-%j.out
set -euo pipefail
umask 027
W=/nfs/work/researcher/review/N10_exact_image_20261029
B=/nfs/work/researcher/Tcc_v0.0.1_20261011
RUN=$W/restored_inputs/Tcc_v0.0.1_20261011/results/supp_v027_20261016/N10
cd "$W"
test -f results/p0/P0_PASS
source "$B/env.sh"
export TCC_SOURCE_FILE="$B/code_v027/v027/Tcc_v0.0.1/src/Tcc.jl"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 JULIA_NUM_THREADS=64 JULIA_PKG_PRECOMPILE_AUTO=0
exec "$JULIA" --startup-file=no --project="$TCC_PROJECT" --threads=64 n10_exact_image.jl k02 "$RUN" "$W/results/k02"
