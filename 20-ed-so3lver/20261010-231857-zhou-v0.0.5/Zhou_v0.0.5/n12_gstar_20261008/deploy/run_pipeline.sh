#!/bin/bash
set -euo pipefail
ROOT=/nfs/work/researcher/Zhou005_N12Gstar_20261008
source "$ROOT/deploy/environment.sh"
CODE=$ROOT/code
G=1.0092383457693275
P00= P01=
cleanup_workers() {
    local a=${P00:-} b=${P01:-}
    P00=;P01=
    [[ -z "$a" ]] || { kill "$a" 2>/dev/null || true; wait "$a" 2>/dev/null || true; }
    [[ -z "$b" ]] || { kill "$b" 2>/dev/null || true; wait "$b" 2>/dev/null || true; }
}
trap cleanup_workers EXIT
trap 'exit 143' TERM
trap 'exit 130' INT
stage() {
    "$PYTHON" "$ROOT/deploy/launch_affinity.py" all "$JULIA" --startup-file=no --project="$ROOT/FuzzifiED.jl" --threads=96 "$@"
}
pair_spectrum() {
    local k=$1 pair=$2 output="$ROOT/checkpoints/k${1}_pair${2}"
    local common="$ROOT/checkpoints/k${k}"
    mkdir -p "$output" || return $?
    for folder in run.ckpt segment_spaces.ckpt; do
        [[ -d "$output/$folder" ]] || cp -al "$common/$folder" "$output/$folder" || return $?
    done
    if [[ -f "$output/basis_import.toml" ]]; then
        cmp "$common/basis_import.toml" "$output/basis_import.toml" || return $?
    else
        cp "$common/basis_import.toml" "$output/basis_import.toml" || return $?
    fi
    if [[ "$pair" == 00 ]]; then
        export ZHOU_BLOCKS=s0_s0_L0,s0_s0_L1,s0_s0_L2,s0_s0_L3
    else
        export ZHOU_BLOCKS=s0_s1_L0,s0_s1_L1,s0_s1_L2
    fi
    export TUNED_BUILD_NATIVE=8 TUNED_BUILD_BLAS=24
    unset TUNED_ACTION_THREADS
    printf 'job=%s\nrole=%s\nblocks=%s\nbuild_native=8\nbuild_blas=24\njulia_threads=48\n' "$SLURM_JOB_ID" "$pair" "$ZHOU_BLOCKS" > "$output/execution-${SLURM_JOB_ID}.txt" || return $?
    exec "$PYTHON" "$ROOT/deploy/launch_affinity.py" "$pair" "$JULIA" --startup-file=no --project="$ROOT/FuzzifiED.jl" --threads=48 \
      "$CODE/run_tuned_spectrum.jl" solve 12 "$G" "$k" "$output" "$ROOT/inputs/integer_basis_origin" 48
}
produce_spectrum() {
    local k=$1 a=0 b=0
    stage "$CODE/run_tuned_spectrum.jl" prepare 12 "$G" "$k" "$ROOT/checkpoints/k$k" "$ROOT/inputs/integer_basis_origin" 96 || return $?
    pair_spectrum "$k" 00 > "$ROOT/results/spectrum-k${k}-00-${SLURM_JOB_ID}.log" 2>&1 & P00=$!
    pair_spectrum "$k" 01 > "$ROOT/results/spectrum-k${k}-01-${SLURM_JOB_ID}.log" 2>&1 & P01=$!
    wait "$P00" || a=$?
    P00=
    wait "$P01" || b=$?
    P01=
    if [[ "$a" != 0 && "$a" != 32 ]]; then return "$a";fi
    if [[ "$b" != 0 && "$b" != 32 ]]; then return "$b";fi
    if [[ "$a" == 32 || "$b" == 32 ]]; then return 32;fi
    "$PYTHON" "$ROOT/deploy/merge_spectra.py" "$ROOT/checkpoints/k$k" "$ROOT/checkpoints/k${k}_pair00" "$ROOT/checkpoints/k${k}_pair01"
}

echo "NEW_GSTAR_BEGIN job=$SLURM_JOB_ID N=12 g=$G UTC=$(date -u +%FT%TZ)"
bash "$ROOT/deploy/smoke_pipeline.sh" > "$ROOT/results/smoke-${SLURM_JOB_ID}.log" 2>&1
unset TUNED_LOWN_SMOKE ZHOU_BLOCKS POSTPROCESS_TARGET_ROOT POSTPROCESS_L3_ROOT TUNED_ACTION_THREADS
export TUNED_POSTPROCESS_PROFILE=$ROOT/profile.toml
if produce_spectrum 24; then
    SOURCE=$ROOT/checkpoints/k24
else
    rc=$?
    [[ "$rc" == 32 ]] || exit "$rc"
    echo "K24_WINDOW_INCOMPLETE retaining partial outputs; constructing complete k40 source"
    produce_spectrum 40
    SOURCE=$ROOT/checkpoints/k40
fi
TARGET=$SOURCE
if stage "$CODE/tuned_audit_targets.jl" "$SOURCE" "$TARGET"; then :
else
    rc=$?
    [[ "$rc" == 32 && "$TARGET" != "$ROOT/checkpoints/k40" ]] || exit "$rc"
    produce_spectrum 40
    TARGET=$ROOT/checkpoints/k40
    stage "$CODE/tuned_audit_targets.jl" "$SOURCE" "$TARGET"
fi
printf '%s\n' "$SOURCE" > "$ROOT/results/selected_source_root.txt"
printf '%s\n' "$TARGET" > "$ROOT/results/selected_target_root.txt"
export POSTPROCESS_TARGET_ROOT=$TARGET POSTPROCESS_L3_ROOT=$TARGET TUNED_BUILD_NATIVE=8 TUNED_BUILD_BLAS=64
POST=$ROOT/results/full_post
CURRENT=$ROOT/results/current_kk
stage "$CODE/tuned_postprocess.jl" 12 "$SOURCE" "$POST" 64 "$TARGET"
stage "$CODE/tuned_current_kk.jl" 12 "$SOURCE" "$TARGET" "$POST" "$CURRENT" 64
"$PYTHON" "$CODE/tuned_verify_postprocess.py" "$POST" --profile "$ROOT/profile.toml" --current "$CURRENT" --require-all-sources --output "$ROOT/results/complete_independent_audit.json"
export TUNED_ACTION_THREADS=64
HALF=$ROOT/checkpoints/half
stage "$CODE/half_tuned.jl" blocks 12 "$G" "$HALF" "$ROOT/inputs/half_basis_origin" "$SOURCE" 96 production
stage "$CODE/half_tuned.jl" measure 12 "$G" "$HALF" "$ROOT/inputs/half_basis_origin" "$SOURCE" 96 production "$POST/normalization.toml"
"$PYTHON" "$CODE/tuned_final_summary.py" "$ROOT" --profile "$ROOT/profile.toml"
echo "NEW_GSTAR_PIPELINE_COMPLETE UTC=$(date -u +%FT%TZ) resources=$ROOT/telemetry/job-${SLURM_JOB_ID}"
