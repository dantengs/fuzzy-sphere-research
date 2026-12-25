#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --mem=0
#SBATCH --time=24:00:00
#SBATCH --nodelist=example-node-384-3,example-node-384-4
# N=10 neutral L=0 compressed run on a 376 GiB EPYC node: the root-layer
# acceptance test (arena assembly + iterative W + subspace ED must fit
# without the 1.5TB node).
set -euo pipefail
DEPLOY=$1; OUT=$2
mkdir -p "$OUT"
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
export JULIA_DEPOT_PATH="$DEPLOY/depot"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
{ date -u; hostname; scontrol show job "$SLURM_JOB_ID"; } > "$OUT/node.txt" 2>&1 || true
python3 "$DEPLOY/cluster/measure.py" --bind-physical --output "$OUT" --cpus 64 -- \
    "$JULIA" --startup-file=no --threads=64 --gcthreads=1 \
    --project="$DEPLOY" "$DEPLOY/experiments/compressed_sector.jl" \
    run 10 0 0 0 0.0 "$OUT" 12 \
    > "$OUT/process.log" 2>&1
date -u > "$OUT/COMPLETE"
