#!/bin/bash
set -euo pipefail
DEPLOY=$1 BASE=$2 OUT=$3
mkdir -p "$OUT"
export JULIA_DEPOT_PATH="$DEPLOY/depot" OPENBLAS_NUM_THREADS=1 BENCH_REPEATS=1
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
for MODEL in o5 dqcp; do
    srun "$JULIA" --startup-file=no --compiled-modules=no --threads=4 --project="$DEPLOY" \
        "$DEPLOY/experiments/single_job_bench.jl" prepare "$MODEL" 4 "$OUT/$MODEL.jls"
    for VERSION in baseline new; do
        PROJECT=$DEPLOY; [[ $VERSION == baseline ]] && PROJECT=$BASE
        srun "$JULIA" --startup-file=no --compiled-modules=no --threads=4 --project="$PROJECT" \
            "$DEPLOY/experiments/single_job_bench.jl" run "$MODEL" 4 "$OUT/$MODEL.jls" "$OUT/${MODEL}_$VERSION" "$VERSION"
    done
done
