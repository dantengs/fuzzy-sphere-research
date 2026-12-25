#!/bin/bash
#SBATCH --job-name=o5_n11_scalar
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=128
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --mem=0
#SBATCH --time=48:00:00
#SBATCH --nodelist=example-node-384-1

set -euo pipefail
DEPLOY=$1; OUT=$2
mkdir -p "$OUT"
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
export JULIA_DEPOT_PATH="$DEPLOY/depot"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
{ date -u; hostname; scontrol show job "$SLURM_JOB_ID"; } > "$OUT/node.txt" 2>&1 || true

# Strict single-socket 128 physical core binding, zero SMT, zero NUMA cross-socket
python3 "$DEPLOY/cluster/measure.py" --bind-physical --output "$OUT" --cpus 128 -- \
    "$JULIA" --startup-file=no --threads=128 --gcthreads=4 \
    --project="$DEPLOY" "$DEPLOY/experiments/compressed_sector.jl" \
    run 11 0 0 0 0.0 "$OUT" 12 \
    > "$OUT/process.log" 2>&1

date -u > "$OUT/COMPLETE"
