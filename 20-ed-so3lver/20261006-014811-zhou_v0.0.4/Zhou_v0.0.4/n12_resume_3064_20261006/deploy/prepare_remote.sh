#!/bin/bash
set -euo pipefail
ROOT=/nfs/work/researcher/Zhou004_N12Resume3064_20261006
OLD=/nfs/work/researcher/ZhouN12KKOPE_20261002_cpu
test ! -e "$ROOT"
mkdir -p "$ROOT"/{code,deploy,inputs,results,receipts,checkpoints/half,depot,telemetry,smoke}
cp -a /nfs/work/researcher/Zhou004_CPU_ALLOC_AB_20261005/packages/candidate "$ROOT/FuzzifiED.jl"
# Hardlinks protect input payloads from unrelated path cleanup; no writes through these snapshots.
cp -al "$OLD/checkpoints/half" "$ROOT/inputs/half"
cp -al "$OLD/inputs/source" "$ROOT/inputs/source"
cp -al "$OLD/results/full_post" "$ROOT/results/full_post"
cp -al "$OLD/results/current_kk" "$ROOT/results/current_kk"
cp -a "$OLD/results/complete_independent_audit.json" "$ROOT/results/complete_independent_audit.json"
cp -a "$OLD/results/thread_benchmark" "$ROOT/results/thread_benchmark"
cp -a "$OLD/telemetry" "$ROOT/receipts/job3064_telemetry"
cp -a "$OLD/code/half_runner.jl" "$OLD/code/half_model.jl" "$ROOT/inputs/"
echo "RESUME_LAYOUT_READY $ROOT"
