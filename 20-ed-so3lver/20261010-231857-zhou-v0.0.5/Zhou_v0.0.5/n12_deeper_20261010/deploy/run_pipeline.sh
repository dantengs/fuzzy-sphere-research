#!/bin/bash
set -euo pipefail
source /nfs/work/researcher/Zhou005_N12Deeper_20261010/deploy/environment.sh
CODE=$ROOT/reference/code
G=1.0092383457693275
K=40
P00= P01=
cleanup_workers() {
    local a=${P00:-} b=${P01:-}
    P00=; P01=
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
    local pair=$1 output="$ROOT/checkpoints/k40_pair${1}"
    local common="$ROOT/checkpoints/k40"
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
    # Preserve the validated two-socket v0.0.5 spectrum policy.
    export TUNED_BUILD_NATIVE=8 TUNED_BUILD_BLAS=24
    unset TUNED_ACTION_THREADS
    exec "$PYTHON" "$ROOT/deploy/launch_affinity.py" "$pair" "$JULIA" --startup-file=no --project="$ROOT/FuzzifiED.jl" --threads=48 \
        "$CODE/run_tuned_spectrum.jl" solve 12 "$G" "$K" "$output" "$BASE/inputs/integer_basis_origin" 48
}
echo "N12_DEEPER_V005_BEGIN job=$SLURM_JOB_ID UTC=$(date -u +%FT%TZ)"
bash "$ROOT/deploy/smoke_remote.sh" > "$ROOT/results/smoke-${SLURM_JOB_ID}.log" 2>&1
unset TUNED_LOWN_SMOKE ZHOU_BLOCKS POSTPROCESS_TARGET_ROOT POSTPROCESS_L3_ROOT TUNED_ACTION_THREADS
stage "$CODE/run_tuned_spectrum.jl" prepare 12 "$G" "$K" "$ROOT/checkpoints/k40" "$BASE/inputs/integer_basis_origin" 96
pair_spectrum 00 > "$ROOT/results/spectrum-k40-00-${SLURM_JOB_ID}.log" 2>&1 & P00=$!
pair_spectrum 01 > "$ROOT/results/spectrum-k40-01-${SLURM_JOB_ID}.log" 2>&1 & P01=$!
a=0; b=0
wait "$P00" || a=$?
P00=
wait "$P01" || b=$?
P01=
[[ "$a" == 0 ]] || exit "$a"
[[ "$b" == 0 ]] || exit "$b"
"$PYTHON" "$ROOT/deploy/merge_spectra.py" "$ROOT/checkpoints/k40" "$ROOT/checkpoints/k40_pair00" "$ROOT/checkpoints/k40_pair01"
export POSTPROCESS_TARGET_ROOT=$ROOT/checkpoints/k40 POSTPROCESS_L3_ROOT=$ROOT/checkpoints/k40
# Full-window metadata reporting is independent of the old prefix10 main audit.
"$JULIA" --startup-file=no "$ROOT/spectrum/audit_windows.jl" "$ROOT/checkpoints/k40" "$ROOT/results/window_audit"
bash "$ROOT/deploy/postprocess.sh"
echo "N12_DEEPER_V005_COMPLETE UTC=$(date -u +%FT%TZ)"
