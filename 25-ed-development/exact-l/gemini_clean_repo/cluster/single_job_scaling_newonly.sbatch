#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
# 256-CPU requests only fit the epyc9755-384 nodes with threads-per-core=1 (the
# epyc7j13-256 nodes expose 128 physical cores). 128 CPU covers the regression
# knee and fits the idle nodes.
#SBATCH --cpus-per-task=128
#SBATCH --hint=nomultithread
#SBATCH --threads-per-core=1
#SBATCH --exclusive
# N=8 ED sweep needs ~5 GiB; an explicit request keeps the job schedulable on
# the 253 GB epyc7j13-256 nodes, which `--mem=0` (253104 MB) just misses.
#SBATCH --mem=200G
#SBATCH --time=06:00:00
# Sweet-spot retest, arena code only: baseline numbers already exist from the
# single_job_20260915{,_v2} campaigns, and the old code cannot read the new
# dataset format (Orbit arena field).
set -euo pipefail
DEPLOY=$1
OUT=$2
MODEL=$3
N=$4
CORES_LIST=${5:-"1 8 16 32 64 128"}
mkdir -p "$OUT"
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
export JULIA_DEPOT_PATH="$DEPLOY/depot"
export JULIA_PKG_PRECOMPILE_AUTO=0 JULIA_EXCLUSIVE=0
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
{ date -u; hostname; lscpu; scontrol show job "$SLURM_JOB_ID"; } > "$OUT/node.txt" 2>&1 || true
run_case() {
    local CORES=$1 LABEL=$2 BLAS=${3:-1} ORTHO=${4:-mgs}
    mkdir -p "$OUT/$LABEL"
    BENCH_BLAS=$BLAS srun --exact --ntasks=1 --cpus-per-task="$CORES" --cpu-bind=cores \
        python3 "$DEPLOY/cluster/measure.py" --bind-physical --output "$OUT/$LABEL" --cpus "$CORES" -- \
        "$JULIA" --startup-file=no --compiled-modules=no --threads="$CORES" --gcthreads=1 \
        --project="$DEPLOY" "$DEPLOY/experiments/single_job_bench.jl" \
        run "$MODEL" "$N" "$OUT/dataset.jls" "$OUT/$LABEL" "$LABEL" scalar "$ORTHO" \
        > "$OUT/$LABEL/process.log" 2>&1
}
if [[ ! -f "$OUT/dataset.jls" ]]; then
    srun --exact --ntasks=1 --cpus-per-task=8 --cpu-bind=cores \
        python3 "$DEPLOY/cluster/measure.py" --bind-physical --output "$OUT/prepare" --cpus 8 -- \
        "$JULIA" --startup-file=no --compiled-modules=no --threads=8 --gcthreads=1 \
        --project="$DEPLOY" "$DEPLOY/experiments/single_job_bench.jl" prepare "$MODEL" "$N" "$OUT/dataset.jls" \
        > "$OUT/prepare.log" 2>&1
fi
for CORES in $CORES_LIST; do run_case "$CORES" "new_$CORES"; done
if [[ "$MODEL" == o5 ]]; then
    run_case 32 new_32_block_blas8 8 block
fi
date -u > "$OUT/COMPLETE"
