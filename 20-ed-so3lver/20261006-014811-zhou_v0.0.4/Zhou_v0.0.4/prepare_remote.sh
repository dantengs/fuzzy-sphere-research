#!/bin/bash
set -euo pipefail
ROOT=/nfs/work/researcher/Zhou_v0.0.4_N10LockedTune_20261003
test ! -e "$ROOT"
mkdir -p "$ROOT"/{code,env,inputs,results,receipts,depot,telemetry,smoke}
SOURCE=/nfs/work/researcher/Zhou_v0.0.3_n10_epyc64_20260924/checkpoints/n10_g0p9437_k32
cp -al "$SOURCE" "$ROOT/inputs/source"
cp -a /nfs/work/researcher/LockedSO5Test_20261002/KrylovKit.jl "$ROOT/KrylovKit.jl"
cp /nfs/work/researcher/LockedSO5Test_20261002/env/Project.toml "$ROOT/env/Project.toml"
sed 's@/nfs/work/researcher/LockedSO5Test_20261002/KrylovKit.jl@/nfs/work/researcher/Zhou_v0.0.4_N10LockedTune_20261003/KrylovKit.jl@g' /nfs/work/researcher/LockedSO5Test_20261002/env/Manifest.toml > "$ROOT/env/Manifest.toml"
sha256sum "$ROOT/KrylovKit.jl/src/eigsolve/lockedlanczos.jl" "$ROOT/env/Project.toml" "$ROOT/env/Manifest.toml"
