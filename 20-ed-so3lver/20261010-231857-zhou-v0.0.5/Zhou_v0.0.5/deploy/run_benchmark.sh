#!/bin/bash
set -euo pipefail
ROOT=/nfs/work/researcher/Zhou_v005_ParallelTune_20261006
source "$ROOT/deploy/environment.sh"
lscpu > "$ROOT/receipts/bench-${SLURM_JOB_ID}-lscpu.txt"
hostname > "$ROOT/receipts/benchmark_node.txt"
for n in 8 10; do
    for run in A1 B1 B2 A2; do
        mode=single
        [[ "$run" == B* ]] && mode=parallel
        "$PYTHON" "$ROOT/code/coordinator.py" benchmark --N "$n" --source-root "$ROOT/inputs/N$n" \
          --output "$ROOT/results/benchmark/N$n/$run" --physics-dir "$ROOT/physics" --julia "$JULIA" --project "$ROOT/env" \
          --mode "$mode" --g-values '.9437,.943651,.9447' --rss-cap-gib 1350 --cross-locked
    done
done
"$PYTHON" "$ROOT/code/release_gate.py" "$ROOT"
echo "V005_PERFORMANCE_RELEASE_ACCEPTED UTC=$(date -u +%FT%TZ)"
