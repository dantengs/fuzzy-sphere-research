#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --hint=nomultithread
#SBATCH --time=00:45:00
#SBATCH --job-name=beta033-e2e-smoke
set -euo pipefail
ROOT=/nfs/work/researcher/alpha_0.1.0_memory/arpack_solver_20260922
export JULIA_LOAD_PATH="$ROOT/vendor:@:@stdlib"
export JULIA_DEPOT_PATH="$ROOT/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export TARGET_SOLVE_BLAS_THREADS=8 TARGET_ORTH_BLAS_THREADS=8
srun --cpu-bind=cores /cluster/releases/current/software/julia/1.11.7/bin/julia --startup-file=no --compiled-modules=no --threads=16 --gcthreads=1 "$ROOT/e2e_code_v2/research/so5_cft_e2e_20260922/test_e2e.jl" "$ROOT/results/N10_four_pilots_2715/N6" "$ROOT/results/N6_e2e_${SLURM_JOB_ID}" 6
