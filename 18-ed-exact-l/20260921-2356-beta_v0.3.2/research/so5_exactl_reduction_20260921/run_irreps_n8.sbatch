#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=256G
#SBATCH --exclusive
#SBATCH --hint=nomultithread
#SBATCH --constraint=epyc9755
#SBATCH --time=04:00:00
#SBATCH --job-name=N8-SO5-1-5-14
set -euo pipefail
DEPLOY=$1
CODE="$DEPLOY/code"
export JULIA_DEPOT_PATH="$DEPLOY/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PROBE_BLAS_THREADS=4
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
mkdir -p "$DEPLOY/results"
srun --cpu-bind=cores python3 "$CODE/cluster/measure.py" --bind-physical --output "$DEPLOY/results" --cpus "$SLURM_CPUS_PER_TASK" -- "$JULIA" --startup-file=no --compiled-modules=no --threads="$SLURM_CPUS_PER_TASK" --gcthreads=1 "$CODE/research/so5_exactl_reduction_20260921/run_irreps_n8.jl" "$DEPLOY/results"
