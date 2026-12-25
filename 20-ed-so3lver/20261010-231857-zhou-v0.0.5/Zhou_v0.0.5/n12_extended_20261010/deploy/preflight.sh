#!/bin/bash
set -euo pipefail
source /nfs/work/researcher/Zhou005_N12Extended_20261010/deploy/environment.sh
"$PYTHON" "$ROOT/deploy/preflight.py" "$ROOT"
"$PYTHON" "$ROOT/deploy/audit_package.py" /nfs/work/researcher/Zhou_v0.0.3_so5n11_epyc64_gstar_20260924/FuzzifiED.jl "$ROOT/FuzzifiED.jl"
"$JULIA" --startup-file=no --project="$ROOT/FuzzifiED.jl" -e 'using FuzzifiED, KrylovKit; println("RUNTIME ", VERSION, " ",pathof(FuzzifiED)," ",pathof(KrylovKit))'
"$PYTHON" -c 'import numpy; print("NUMPY",numpy.__version__)'
for script in "$ROOT"/deploy/*.sh "$ROOT"/deploy/*.sbatch; do bash -n "$script"; done
