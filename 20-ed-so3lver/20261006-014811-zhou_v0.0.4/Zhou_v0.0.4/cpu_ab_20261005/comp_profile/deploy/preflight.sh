#!/bin/bash
set -euo pipefail
ROOT=/nfs/work/researcher/Zhou004_CPU_ALLOC_AB_20261005
export JULIA_DEPOT_PATH=$ROOT/depot:/nfs/work/researcher/Zhou_v0.0.4_N10LockedTune_20261003/depot:/nfs/work/researcher/LockedSO5Test_20261002/depot:/nfs/work/researcher/ZhouN12KKOPE_20261002/depot:/nfs/work/researcher/ZhouN12FreezePilot_20261001_retry2/depot:/nfs/work/researcher/Zhou_v0.0.1/depot
export JULIA_PKG_PRECOMPILE_AUTO=0 OPENBLAS_NUM_THREADS=1
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
PYTHON=/cluster/releases/current/software/python/3.13.15/bin/python3
export PYTHONPATH=/nfs/work/researcher/ZhouN12KKOPE_20261002/runtime/python_deps
"$PYTHON" "$ROOT/optimizer/audit_comp_candidate.py" "$ROOT/packages/baseline" "$ROOT/packages/candidate"
for variant in A B; do
    "$JULIA" --startup-file=no --project="$ROOT/env$variant" -e 'using FuzzifiED,KrylovKit,LinearAlgebra; println("PREFLIGHT ",pathof(FuzzifiED)," ",pathof(KrylovKit))'
done
"$PYTHON" -c 'import numpy; print("NUMPY_PREFLIGHT",numpy.__version__)'
