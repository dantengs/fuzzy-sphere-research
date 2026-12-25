#!/bin/bash
set -euo pipefail
ROOT=/nfs/work/researcher/Zhou_v005_ParallelTune_20261006
source "$ROOT/deploy/environment.sh"
"$PYTHON" "$ROOT/deploy/audit_package.py" /nfs/work/researcher/Zhou_v0.0.3_so5n11_epyc64_gstar_20260924/FuzzifiED.jl "$ROOT/FuzzifiED.jl"
"$JULIA" --startup-file=no --project="$ROOT/env" -e 'using FuzzifiED,KrylovKit,SHA; f=joinpath(dirname(pathof(KrylovKit)),"eigsolve","lockedlanczos.jl"); @assert bytes2hex(open(sha256,f))=="7ce6141ce43453d25eb35f0ec287a89b7b5bb9fa46e9581cadcf2b73a8ddebad"; println("PREFLIGHT ",pathof(FuzzifiED)," ",pathof(KrylovKit))'
"$PYTHON" -c 'import numpy; print("NUMPY",numpy.__version__)'
