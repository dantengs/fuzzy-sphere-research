#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=96
#SBATCH --hint=nomultithread
#SBATCH --constraint=intel
#SBATCH --mem=180G
#SBATCH --time=00:40:00
#SBATCH --job-name=n10-complete-solvers
set -euo pipefail
ROOT=/nfs/work/researcher/alpha_0.1.0_memory/arpack_solver_20260922
SOURCE=/nfs/work/researcher/alpha_0.1.0_memory/alpha020_forecast_fresh_20260921/code
INPUT=/nfs/work/researcher/alpha_0.1.0_memory/alpha020_forecast_fresh_20260921/results/n10
OUT="$ROOT/n10_complete"
mkdir -p "$OUT"
export JULIA_DEPOT_PATH="$ROOT/depot:/home/researcher/.julia"
export JULIA_LOAD_PATH="$ROOT/vendor:@:@stdlib"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
scontrol show job "$SLURM_JOB_ID" > "$OUT/n10_complete_job.txt"
srun --cpu-bind=cores /cluster/releases/current/software/julia/1.11.7/bin/julia --startup-file=no --compiled-modules=no --project="$ROOT/env" --threads=96 --gcthreads=1 "$ROOT/n10_complete_probe.jl" "$SOURCE" "$INPUT" "$OUT"

