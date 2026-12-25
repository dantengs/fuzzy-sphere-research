#!/bin/bash
set -euo pipefail
ROOT=/nfs/work/researcher/Zhou004_N12Resume3064_20261006
export JULIA_DEPOT_PATH=$ROOT/depot:/nfs/work/researcher/ZhouN12KKOPE_20261002_cpu/depot:/nfs/work/researcher/ZhouN12KKOPE_20261002/depot:/nfs/work/researcher/ZhouN12FreezePilot_20261001_retry2/depot:/nfs/work/researcher/Zhou_v0.0.1/depot
export JULIA_PKG_PRECOMPILE_AUTO=0 OPENBLAS_NUM_THREADS=1 HALF_BUILD_NATIVE=1 HALF_BUILD_BLAS=1 HALF_ACTION_THREADS=1
/cluster/releases/current/software/julia/1.11.7/bin/julia --startup-file=no --project="$ROOT/FuzzifiED.jl" --threads=4 \
  "$ROOT/code/half_resume.jl" preflight "$ROOT/receipts/index_preflight" "$ROOT/inputs/half" "$ROOT/inputs/source" "$ROOT/code/import_manifest.toml" 4
