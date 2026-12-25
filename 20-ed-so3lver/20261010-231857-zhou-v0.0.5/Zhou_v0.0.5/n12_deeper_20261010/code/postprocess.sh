#!/usr/bin/env bash
# New spectrum gauge, unchanged verified v005 physics. No scheduler commands.
set -euo pipefail
: "${JULIA:?Julia executable}" "${JULIA_PROJECT:?approved 673/937 environment}"
: "${PYTHON:?Python with numpy}" "${SPECTRUM_ROOT:?new complete k40 spectrum}"
: "${REFERENCE_CODE:?immutable old v005 code directory}" "${RESULT_ROOT:?new result directory}"
: "${TUNED_POSTPROCESS_PROFILE:?explicit approved profile}"
CODE=${CODE:-$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)}
N=${N:-12}; JULIA_THREADS=${JULIA_THREADS:-96}; ACTION_THREADS=${ACTION_THREADS:-64}
RUN_CURRENT=${RUN_CURRENT:-1}
export TUNED_REFERENCE_CODE="$REFERENCE_CODE" POSTPROCESS_MODULE_DIR="$REFERENCE_CODE"
export POSTPROCESS_TARGET_ROOT="$SPECTRUM_ROOT" POSTPROCESS_L3_ROOT="$SPECTRUM_ROOT"
export TUNED_BUILD_NATIVE=${TUNED_BUILD_NATIVE:-8} TUNED_BUILD_BLAS=${TUNED_BUILD_BLAS:-64}
export EXT_OPE_RANK2=1
[[ "$N" == 12 || ( "$N" == 6 && "${TUNED_LOWN_SMOKE:-0}" == 1 ) ]] || { echo 'Only N12 production / explicit N6 smoke'; exit 2; }
mkdir -p "$RESULT_ROOT"
stage() { "$JULIA" --startup-file=no --project="$JULIA_PROJECT" --threads="$JULIA_THREADS" "$@"; }
# Prefix10 remains only the calibration/main-post source view. The extension below loads ALL saved L0/L1.
stage "$REFERENCE_CODE/tuned_audit_targets.jl" "$SPECTRUM_ROOT" "$SPECTRUM_ROOT"
stage "$REFERENCE_CODE/tuned_postprocess.jl" "$N" "$SPECTRUM_ROOT" "$RESULT_ROOT/full_post" "$ACTION_THREADS" "$SPECTRUM_ROOT"
verify_args=("$RESULT_ROOT/full_post" --profile "$TUNED_POSTPROCESS_PROFILE" --output "$RESULT_ROOT/main_independent_audit.json")
if [[ "$RUN_CURRENT" == 1 ]]; then
    stage "$REFERENCE_CODE/tuned_current_kk.jl" "$N" "$SPECTRUM_ROOT" "$SPECTRUM_ROOT" "$RESULT_ROOT/full_post" "$RESULT_ROOT/current_kk" "$ACTION_THREADS"
    verify_args+=(--current "$RESULT_ROOT/current_kk" --require-all-sources)
fi
"$PYTHON" "$REFERENCE_CODE/tuned_verify_postprocess.py" "${verify_args[@]}"
stage "$CODE/candidate_extended_ope.jl" "$N" "$SPECTRUM_ROOT" "$RESULT_ROOT/full_post" "$RESULT_ROOT/extended_ope" "$ACTION_THREADS"
extended_args=("$RESULT_ROOT/extended_ope" "$SPECTRUM_ROOT" "$RESULT_ROOT/full_post")
[[ "$N" == 12 ]] || extended_args+=(--allow-low-n)
"$PYTHON" "$CODE/candidate_verify_extended.py" "${extended_args[@]}"
"$PYTHON" "$CODE/summarize_deeper.py" "$RESULT_ROOT/extended_ope" "$RESULT_ROOT/deeper_window_summary.txt"
echo 'DEEPER_FINITE_WINDOW_OPE_NUMERICAL_GATES_PASSED; higher primary identities remain subject to guarded-window analysis'
