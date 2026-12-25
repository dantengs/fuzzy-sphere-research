#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=128G
#SBATCH --hint=nomultithread
#SBATCH --time=02:00:00
#SBATCH --job-name=beta033-N10-target-full
set -euo pipefail
DEPLOY=$1
DATA=/nfs/work/researcher/alpha_0.1.0_memory/beta032_N10_group_20260921/results
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
export JULIA_DEPOT_PATH="$DEPLOY/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 TARGET_BLAS_THREADS=1
export TARGET_ORTH_BLAS_THREADS=8 TARGET_BASIS_SECONDS=5400
export JULIA_LOAD_PATH="$DEPLOY/vendor:@:@stdlib"
OUT="$DEPLOY/results/N10_full_${SLURM_JOB_ID}"
SCRIPT="$DEPLOY/target_code_v2/research/N10_arpack_target_20260922"
mkdir -p "$OUT"
srun --cpu-bind=cores "$JULIA" --startup-file=no --compiled-modules=no --threads=32 "$SCRIPT/test_small.jl" "$OUT/small"
srun --cpu-bind=cores "$JULIA" --startup-file=no --compiled-modules=no --threads=32 "$SCRIPT/pipeline.jl" "$DATA" "$OUT/pilot" 32
srun --cpu-bind=cores "$JULIA" --startup-file=no --compiled-modules=no --threads=32 "$SCRIPT/pipeline.jl" "$DATA" "$OUT/full" --full
