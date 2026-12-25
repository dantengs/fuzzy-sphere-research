#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --hint=nomultithread
#SBATCH --time=12:00:00
#SBATCH --mem=0
#SBATCH --nodelist=example-node-1536-0
# N=9 dense-vs-iterative cross-check for the compressed route (Phase 1b validation).
set -euo pipefail
DEPLOY=$1; OUT=$2
mkdir -p "$OUT"
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
export JULIA_DEPOT_PATH="$DEPLOY/depot"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
for SECTOR in "0 0 0.0 neutral" "1 1 2.0 charged"; do
    set -- $SECTOR
    Q1=$1; PAR=$2; CAS=$3; LABEL=$4
    mkdir -p "$OUT/$LABEL"
    python3 "$DEPLOY/cluster/measure.py" --bind-physical --output "$OUT/$LABEL" --cpus 64 -- \
        "$JULIA" --startup-file=no --threads=64 --gcthreads=1 \
        --project="$DEPLOY" "$DEPLOY/experiments/compressed_sector.jl" \
        check 9 0 "$Q1" "$PAR" "$CAS" "$OUT/$LABEL" 12 \
        > "$OUT/$LABEL/process.log" 2>&1
done
date -u > "$OUT/COMPLETE"
