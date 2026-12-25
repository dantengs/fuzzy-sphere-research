#!/bin/bash
set -euo pipefail
ROOT=/nfs/work/researcher/Zhou004_N12Resume3064_20261006
BASE=/nfs/work/researcher/Zhou_v0.0.3_so5n11_epyc64_gstar_20260924/FuzzifiED.jl
export JULIA_DEPOT_PATH=$ROOT/depot:/nfs/work/researcher/ZhouN12KKOPE_20261002_cpu/depot:/nfs/work/researcher/ZhouN12KKOPE_20261002/depot:/nfs/work/researcher/ZhouN12FreezePilot_20261001_retry2/depot:/nfs/work/researcher/Zhou_v0.0.1/depot
export JULIA_PKG_PRECOMPILE_AUTO=0 OPENBLAS_NUM_THREADS=1
PYTHON=/cluster/releases/current/software/python/3.13.15/bin/python3
export PYTHONPATH=/nfs/work/researcher/ZhouN12KKOPE_20261002/runtime/python_deps
"$PYTHON" "$ROOT/deploy/audit_comp_candidate.py" "$BASE" "$ROOT/FuzzifiED.jl"
/cluster/releases/current/software/julia/1.11.7/bin/julia --startup-file=no --project="$ROOT/FuzzifiED.jl" -e 'using FuzzifiED,KrylovKit; println("PREFLIGHT ",pathof(FuzzifiED)," KrylovKit=",pathof(KrylovKit))'
"$PYTHON" -c 'import numpy; print("NUMPY",numpy.__version__)'
