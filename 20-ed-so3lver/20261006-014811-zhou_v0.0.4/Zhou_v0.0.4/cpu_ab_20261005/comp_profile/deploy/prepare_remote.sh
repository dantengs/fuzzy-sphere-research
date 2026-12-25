#!/bin/bash
set -euo pipefail
ROOT=/nfs/work/researcher/Zhou004_CPU_ALLOC_AB_20261005
test ! -e "$ROOT"
mkdir -p "$ROOT"/{code,deploy,optimizer,packages,envA,envB,inputs,results,receipts,depot,telemetry}
BASE=/nfs/work/researcher/Zhou_v0.0.3_so5n11_epyc64_gstar_20260924/FuzzifiED.jl
cp -a "$BASE" "$ROOT/packages/baseline"
cp -a "$BASE" "$ROOT/packages/candidate"
cp -a /nfs/work/researcher/LockedSO5Test_20261002/KrylovKit.jl "$ROOT/KrylovKit.jl"
cp -al /nfs/work/researcher/Zhou_v0.0.3_n10_epyc64_20260924/checkpoints/n10_g0p9437_k32 "$ROOT/inputs/N10"
for variant in A B; do
    cp /nfs/work/researcher/Zhou_v0.0.4_N10LockedTune_20261003/env/Project.toml "$ROOT/env$variant/Project.toml"
    pkg=baseline
    [[ "$variant" == B ]] && pkg=candidate
    sed -e "s@/nfs/work/researcher/Zhou_v0.0.4_N10LockedTune_20261003/KrylovKit.jl@$ROOT/KrylovKit.jl@g" \
        -e "s@$BASE@$ROOT/packages/$pkg@g" \
        /nfs/work/researcher/Zhou_v0.0.4_N10LockedTune_20261003/env/Manifest.toml > "$ROOT/env$variant/Manifest.toml"
done
echo REMOTE_LAYOUT_READY
