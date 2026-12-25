#!/bin/bash
set -euo pipefail
ROOT=/nfs/work/researcher/ZhouN12LockedTuning_20261002
test ! -e "$ROOT"
mkdir -p "$ROOT"/{code,env,inputs,results,receipts,depot,telemetry,smoke}
cp -al /nfs/work/researcher/ZhouN12KKOPE_20261002_cpu/inputs/source "$ROOT/inputs/source"
cp -a /nfs/work/researcher/LockedSO5Test_20261002/KrylovKit.jl "$ROOT/KrylovKit.jl"
cp /nfs/work/researcher/LockedSO5Test_20261002/env/Project.toml "$ROOT/env/Project.toml"
sed 's@/nfs/work/researcher/LockedSO5Test_20261002/KrylovKit.jl@/nfs/work/researcher/ZhouN12LockedTuning_20261002/KrylovKit.jl@g' /nfs/work/researcher/LockedSO5Test_20261002/env/Manifest.toml > "$ROOT/env/Manifest.toml"
cp /nfs/work/researcher/ZhouN12KKOPE_20261002_cpu/results/thread_benchmark/selected_threads.txt "$ROOT/receipts/builder_threads.txt"
sha256sum "$ROOT/KrylovKit.jl/src/eigsolve/lockedlanczos.jl" "$ROOT/env/Project.toml" "$ROOT/env/Manifest.toml"
