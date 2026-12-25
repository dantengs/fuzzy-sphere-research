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
#SBATCH --job-name=N8-SO5-fixed
set -euo pipefail
DEPLOY=$1
CODE="$DEPLOY/code"
export JULIA_DEPOT_PATH="$DEPLOY/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PROBE_BLAS_THREADS=4
# Candidate configuration: only the dense C2 eigenphase uses 32 BLAS threads.
# The runner restores 4 after that phase, including on exceptions.
export EIGEN_BLAS_THREADS=32
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
mkdir -p "$DEPLOY/results"
srun --cpu-bind=cores python3 "$CODE/cluster/measure.py" --bind-physical --output "$DEPLOY/results" --cpus "$SLURM_CPUS_PER_TASK" -- "$JULIA" --startup-file=no --compiled-modules=no --threads="$SLURM_CPUS_PER_TASK" --gcthreads=1 "$CODE/research/so5_exactl_reduction_20260921/run_irreps_n8.jl" "$DEPLOY/results"
"$JULIA" --startup-file=no "$CODE/research/so5_exactl_reduction_20260921/compare_fixed_n8.jl" /nfs/work/researcher/alpha_0.1.0_memory/exactl_so5_irreps_n8_20260921_2142/results "$DEPLOY/results"
