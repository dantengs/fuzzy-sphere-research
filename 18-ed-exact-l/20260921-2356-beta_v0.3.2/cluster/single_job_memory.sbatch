#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=256
#SBATCH --hint=nomultithread
#SBATCH --threads-per-core=1
#SBATCH --exclusive
#SBATCH --mem=0
#SBATCH --time=02:00:00
set -euo pipefail
DEPLOY=$1 TOOLS=$2 OUT=$3 MODEL=$4 N=$5
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
export JULIA_DEPOT_PATH="$DEPLOY/depot" JULIA_EXCLUSIVE=0
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
run_case() {
    local CORES=$1 GC=$2 MODE=$3 LABEL=$4
    local PREFIX=()
    [[ $MODE == interleave ]] && PREFIX=(python3 "$TOOLS/numa_interleave.py" --)
    mkdir -p "$OUT/$LABEL"
    BENCH_GC_THREADS=$GC BENCH_MEMORY_POLICY=$MODE srun --exact --ntasks=1 \
        --cpus-per-task="$CORES" --cpu-bind=cores \
        python3 "$DEPLOY/cluster/measure.py" --bind-physical --output "$OUT/$LABEL" --cpus "$CORES" -- \
        "${PREFIX[@]}" "$JULIA" --startup-file=no --compiled-modules=no --threads="$CORES" --gcthreads="$GC" \
        --project="$DEPLOY" "$TOOLS/single_job_bench.jl" run "$MODEL" "$N" "$OUT/dataset.jls" "$OUT/$LABEL" "$LABEL" \
        > "$OUT/$LABEL/process.log" 2>&1
}
run_case 256 1 interleave new_256_numa
if [[ "$MODEL" == o5 ]]; then
    run_case 64 8 default new_64_gc8
    run_case 256 8 default new_256_gc8
fi
date -u > "$OUT/MEMORY_COMPLETE"
