#!/bin/bash
#SBATCH --partition=long
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=128G
#SBATCH --hint=nomultithread
#SBATCH --time=02:00:00
#SBATCH --job-name=N10-vector-repair-checks
set -euo pipefail
ROOT=/nfs/work/researcher/alpha_0.1.0_memory/arpack_solver_20260922
DATA=/nfs/work/researcher/alpha_0.1.0_memory/beta032_N10_group_20260921/results
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
export JULIA_DEPOT_PATH="$ROOT/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export JULIA_LOAD_PATH="$ROOT/vendor:@:@stdlib"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 TARGET_BLAS_THREADS=1 REPAIR_DENSE_BLAS_THREADS=8
export REPAIR_SMALL_REPORT="$ROOT/results/N6_vector_repair_v1/report.toml"
SCRIPT="$ROOT/vector_repair_code_v1/repair.jl"
srun --cpu-bind=cores "$JULIA" --startup-file=no --compiled-modules=no --threads=32 "$SCRIPT" "$ROOT/target_code_v4" "$DATA" small "$ROOT/results/N10_four_pilots_2715/N6/vector" "$ROOT/results/N6_vector_repair_v1"
srun --cpu-bind=cores "$JULIA" --startup-file=no --compiled-modules=no --threads=32 "$SCRIPT" "$ROOT/target_code_v4" "$DATA" diagnose "$ROOT/results/N10_vector_full_2722" "$ROOT/results/N10_vector_repair_diagnostic_v1"
