#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --hint=nomultithread
#SBATCH --time=00:30:00
#SBATCH --job-name=beta032-N10-root
set -euo pipefail
DEPLOY=$1
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
export JULIA_DEPOT_PATH="$DEPLOY/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
mkdir -p "$DEPLOY/results/root_factors"
srun --cpu-bind=cores python3 "$DEPLOY/code/cluster/measure.py" --bind-physical --output "$DEPLOY/results/root_factors" --cpus 4 -- "$JULIA" --startup-file=no --compiled-modules=no --threads=4 "$DEPLOY/code/research/N10_group_theory_20260921/run_root_factors.jl" "$DEPLOY/results/coefficients" "$DEPLOY/results/root_factors"
