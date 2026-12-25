#!/bin/bash
set -euo pipefail
ROOT=/nfs/work/researcher/Zhou_v005_ParallelTune_20261006
test ! -e "$ROOT"
mkdir -p "$ROOT"/{code,physics,deploy,env,inputs,results,receipts,depot,telemetry}
cp -a /nfs/work/researcher/Zhou004_CPU_ALLOC_AB_20261005/packages/candidate "$ROOT/FuzzifiED.jl"
cp -a /nfs/work/researcher/LockedSO5Test_20261002/KrylovKit.jl "$ROOT/KrylovKit.jl"
cp /nfs/work/researcher/Zhou004_CPU_ALLOC_AB_20261005/envB/Project.toml "$ROOT/env/Project.toml"
sed -e "s@/nfs/work/researcher/Zhou004_CPU_ALLOC_AB_20261005/packages/candidate@$ROOT/FuzzifiED.jl@g" \
    -e "s@/nfs/work/researcher/Zhou004_CPU_ALLOC_AB_20261005/KrylovKit.jl@$ROOT/KrylovKit.jl@g" \
    /nfs/work/researcher/Zhou004_CPU_ALLOC_AB_20261005/envB/Manifest.toml > "$ROOT/env/Manifest.toml"
cp -al /nfs/work/researcher/Zhou004_CPU_AB_20261005/inputs/N8 "$ROOT/inputs/N8"
cp -al /nfs/work/researcher/Zhou004_CPU_AB_20261005/inputs/N10 "$ROOT/inputs/N10"
cp -al /nfs/work/researcher/ZhouN12KKOPE_20261002_cpu/inputs/source "$ROOT/inputs/N12"
echo "V005_LAYOUT_READY $ROOT"
