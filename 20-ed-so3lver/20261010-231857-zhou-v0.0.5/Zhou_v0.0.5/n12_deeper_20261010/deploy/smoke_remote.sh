#!/bin/bash
set -euo pipefail
source /nfs/work/researcher/Zhou005_N12Deeper_20261010/deploy/environment.sh
REFERENCE_CODE=$ROOT/reference/code
SOURCE=$ROOT/smoke/integer_N6_k40
export TUNED_LOWN_SMOKE=1 TUNED_BUILD_NATIVE=2 TUNED_BUILD_BLAS=2 TUNED_ACTION_THREADS=2
export ZHOU_BLOCKS=s0_s0_L0,s0_s0_L1,s0_s0_L2,s0_s0_L3,s0_s1_L0,s0_s1_L1,s0_s1_L2
"$JULIA" --startup-file=no --project="$ROOT/FuzzifiED.jl" --threads=4 "$REFERENCE_CODE/run_tuned_spectrum.jl" prepare 6 .95 40 "$SOURCE" "$BASE/inputs/lowN/integer_N6" 4
"$JULIA" --startup-file=no --project="$ROOT/FuzzifiED.jl" --threads=4 "$REFERENCE_CODE/run_tuned_spectrum.jl" solve 6 .95 40 "$SOURCE" "$BASE/inputs/lowN/integer_N6" 4
"$PYTHON" "$ROOT/deploy/make_smoke_profile.py" 6 "$SOURCE" "$ROOT/smoke/profile.toml" "$REFERENCE_CODE"
"$JULIA" --startup-file=no "$ROOT/spectrum/audit_windows.jl" "$SOURCE" "$ROOT/smoke/window_audit" 40 1
export N=6 JULIA_THREADS=4 ACTION_THREADS=2 RUN_CURRENT=1
export JULIA_PROJECT=$ROOT/FuzzifiED.jl SPECTRUM_ROOT=$SOURCE REFERENCE_CODE RESULT_ROOT=$ROOT/smoke/results
export CODE=$ROOT/code TUNED_POSTPROCESS_PROFILE=$ROOT/smoke/profile.toml
bash "$ROOT/code/postprocess.sh"
echo NEW_GAUGE_N6_K40_ALL_GATES_PASSED
