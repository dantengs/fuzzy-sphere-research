#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --mem=0
#SBATCH --time=04:00:00
#
# Usage:
#   sbatch run_n8_pipeline.sbatch DEPLOY OUT MODEL MODE [HWROUTE] [OPROUTE] [SECTORS]
#
set -euo pipefail
DEPLOY=$1; OUT=$2; MODEL=$3; MODE=$4; ROUTE=${5:-auto}; OPS=${6:-stream}; SECT=${7:-}
mkdir -p "$OUT"
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
export JULIA_DEPOT_PATH="$DEPLOY/depot"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
{ date -u; hostname; scontrol show job "$SLURM_JOB_ID"; } > "$OUT/node.txt" 2>&1 || true
ARGS=("$MODEL" 8 "$OUT" "$MODE" "$ROUTE" "$OPS")
[[ -n "$SECT" ]] && ARGS+=("$SECT")

python3 "$DEPLOY/cluster/measure.py" --bind-physical --output "$OUT" --cpus 64 -- \
    "$JULIA" --startup-file=no --threads=64 --gcthreads=1 \
    --project="$DEPLOY" "$DEPLOY/experiments/n8_pipeline.jl" \
    "${ARGS[@]}" \
    > "$OUT/process.log" 2>&1
date -u > "$OUT/COMPLETE"
