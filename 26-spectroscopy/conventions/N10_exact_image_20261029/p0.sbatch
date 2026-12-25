#!/bin/bash
# N=10 P0: regression of frozen edge_arrays on restored data + timing. Read-only on restored inputs.
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --nodelist=epyc7j13-256-0
#SBATCH --mem=200G
#SBATCH --time=04:00:00
#SBATCH --job-name=N10_P0
#SBATCH --chdir=/nfs/work/researcher/review/N10_exact_image_20261029
#SBATCH --output=/nfs/work/researcher/review/N10_exact_image_20261029/slurm-%j.out
set -euo pipefail
umask 027
W=/nfs/work/researcher/review/N10_exact_image_20261029
B=/nfs/work/researcher/Tcc_v0.0.1_20261011
RUN=$W/restored_inputs/Tcc_v0.0.1_20261011/results/supp_v027_20261016/N10
cd "$W"
test -f RESTORE_DONE && grep -q 'VERIFY_EXIT 0' restore.log
source "$B/env.sh"
export TCC_SOURCE_FILE="$B/code_v027/v027/Tcc_v0.0.1/src/Tcc.jl"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 JULIA_NUM_THREADS=64 JULIA_PKG_PRECOMPILE_AUTO=0
"$JULIA" --startup-file=no --threads=1 n10_exact_image.jl --parse-only
exec "$JULIA" --startup-file=no --project="$TCC_PROJECT" --threads=64 n10_exact_image.jl p0 "$RUN" "$W/results/p0"
