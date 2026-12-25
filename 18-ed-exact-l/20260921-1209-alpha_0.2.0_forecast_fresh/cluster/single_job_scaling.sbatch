#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=256
#SBATCH --hint=nomultithread
#SBATCH --threads-per-core=1
#SBATCH --exclusive
#SBATCH --mem=0
#SBATCH --time=04:00:00
set -euo pipefail
DEPLOY=$1
BASE=$2
OUT=$3
MODEL=$4
N=$5
mkdir -p "$OUT"
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
export JULIA_DEPOT_PATH="$DEPLOY/depot"
export JULIA_PKG_PRECOMPILE_AUTO=0 JULIA_EXCLUSIVE=0
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
{ date -u; hostname; lscpu; scontrol show job "$SLURM_JOB_ID"; command -v numactl && numactl --hardware; } > "$OUT/node.txt" 2>&1 || true
run_case() {
    local PROJECT=$1 CORES=$2 LABEL=$3 BLAS=${4:-1} ORTHO=${5:-mgs}
    mkdir -p "$OUT/$LABEL"
    BENCH_BLAS=$BLAS srun --exact --ntasks=1 --cpus-per-task="$CORES" --cpu-bind=cores \
        python3 "$DEPLOY/cluster/measure.py" --bind-physical --output "$OUT/$LABEL" --cpus "$CORES" -- \
        "$JULIA" --startup-file=no --compiled-modules=no --threads="$CORES" --gcthreads=1 \
        --project="$PROJECT" "$DEPLOY/experiments/single_job_bench.jl" \
        run "$MODEL" "$N" "$OUT/dataset.jls" "$OUT/$LABEL" "$LABEL" scalar "$ORTHO" \
        > "$OUT/$LABEL/process.log" 2>&1
}
srun --exact --ntasks=1 --cpus-per-task=8 --cpu-bind=cores \
    python3 "$DEPLOY/cluster/measure.py" --bind-physical --output "$OUT/prepare" --cpus 8 -- \
    "$JULIA" --startup-file=no --compiled-modules=no --threads=8 --gcthreads=1 \
    --project="$DEPLOY" "$DEPLOY/experiments/single_job_bench.jl" prepare "$MODEL" "$N" "$OUT/dataset.jls" \
    > "$OUT/prepare.log" 2>&1
run_case "$DEPLOY" 8 new_8
run_case "$BASE" 1 baseline_1
for CORES in 1 16 32 64 128 256; do run_case "$DEPLOY" "$CORES" "new_$CORES"; done
run_case "$BASE" 32 baseline_32
if [[ "$MODEL" == o5 ]]; then
    run_case "$DEPLOY" 32 new_32_block_blas8 8 block
fi
date -u > "$OUT/COMPLETE"
