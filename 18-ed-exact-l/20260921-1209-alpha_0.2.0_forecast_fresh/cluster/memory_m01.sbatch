#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --hint=nomultithread
#SBATCH --time=02:00:00
set -euo pipefail
DEPLOY=$1
MODE=$2
OUT=$3
mkdir -p "$OUT"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export JULIA_PKG_PRECOMPILE_AUTO=0
export JULIA_DEPOT_PATH="$DEPLOY/depot"
scontrol show job "$SLURM_JOB_ID" > "$OUT/job.txt"
sha256sum "$DEPLOY/models/SO5DQCP/src/blocks.jl" > "$OUT/source.sha256"
srun --cpu-bind=cores python3 "$DEPLOY/cluster/measure.py" --bind-physical --output "$OUT" --cpus 16 -- /cluster/releases/current/software/julia/1.11.7/bin/julia --startup-file=no --compiled-modules=no --project=@stdlib --threads=16 --gcthreads=1 "$DEPLOY/experiments/memory_m01.jl" 8 "$MODE" "$OUT"
