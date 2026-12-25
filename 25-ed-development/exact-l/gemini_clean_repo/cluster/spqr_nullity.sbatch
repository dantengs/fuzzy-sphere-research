#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --hint=nomultithread
#SBATCH --threads-per-core=1
#SBATCH --mem=128G
#SBATCH --time=04:00:00
#
# Exact HW dimension via SPQR of the raising map (N2d prototype). Cheap
# cross-check of the Chebyshev extractor: 10 s at N=8 versus an 8-minute
# Chebyshev filter, and versus a multi-hour dense C2 diagonalisation at N=9.
#
#   sbatch spqr_nullity.sbatch DEPLOY OUT N [L q1 parity] [basis]
set -euo pipefail
DEPLOY=$1; OUT=$2; shift 2
mkdir -p "$OUT"
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
export JULIA_DEPOT_PATH="$DEPLOY/depot"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
{ date -u; hostname; scontrol show job "$SLURM_JOB_ID"; } > "$OUT/node.txt" 2>&1 || true
python3 "$DEPLOY/cluster/measure.py" --bind-physical --output "$OUT" --cpus 8 -- \
    "$JULIA" --startup-file=no --threads=8 --gcthreads=1 \
    --project="$DEPLOY" "$DEPLOY/experiments/spqr_nullity.jl" "$@" \
    > "$OUT/process.log" 2>&1
date -u > "$OUT/COMPLETE"
