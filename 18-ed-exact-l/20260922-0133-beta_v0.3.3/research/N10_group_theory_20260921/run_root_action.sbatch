#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=32G
#SBATCH --hint=nomultithread
#SBATCH --time=00:30:00
#SBATCH --job-name=beta032-N10-action
set -euo pipefail
DEPLOY=$1
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
export JULIA_DEPOT_PATH="$DEPLOY/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 ROOT_ACTION_REPETITIONS=3 ROOT_ACTION_BLAS_THREADS=1
mkdir -p "$DEPLOY/results/root_action"
srun --cpu-bind=cores python3 "$DEPLOY/code/cluster/measure.py" --bind-physical --output "$DEPLOY/results/root_action" --cpus 32 -- "$JULIA" --startup-file=no --compiled-modules=no --threads=32 "$DEPLOY/code/research/N10_group_theory_20260921/run_root_action.jl" "$DEPLOY/results/root_factors" "$DEPLOY/results/coefficients" "$DEPLOY/results/root_action"
