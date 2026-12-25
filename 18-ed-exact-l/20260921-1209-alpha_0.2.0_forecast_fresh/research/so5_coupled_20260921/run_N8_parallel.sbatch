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
set -euo pipefail
DEPLOY=$1
CODE="$DEPLOY/code"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PROBE_BLAS_THREADS=4 PILOT_RANK=32
export JULIA_DEPOT_PATH="$DEPLOY/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
srun --cpu-bind=cores python3 "$CODE/cluster/measure.py" --bind-physical --output "$DEPLOY/results/pilot" --cpus 32 -- /cluster/releases/current/software/julia/1.11.7/bin/julia --startup-file=no --compiled-modules=no --threads=32 --gcthreads=1 "$CODE/research/so5_coupled_20260921/pilot_N8_parallel.jl" "$DEPLOY/results/pilot"