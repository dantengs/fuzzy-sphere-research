#!/bin/bash
set -euo pipefail
source /nfs/work/researcher/Zhou005_N12Deeper_20261010/deploy/environment.sh
export CODE=$ROOT/code JULIA_PROJECT=$ROOT/FuzzifiED.jl
export SPECTRUM_ROOT=$ROOT/checkpoints/k40 REFERENCE_CODE=$ROOT/reference/code RESULT_ROOT=$ROOT/results
export N=12 JULIA_THREADS=96 ACTION_THREADS=64 RUN_CURRENT=1
# Reuse the verified v005 Xeon policy; no N11 candidate code is loaded.
export TUNED_BUILD_NATIVE=4 TUNED_BUILD_BLAS=32
exec "$PYTHON" "$ROOT/deploy/launch_affinity.py" all bash "$ROOT/code/postprocess.sh"
