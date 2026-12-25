#!/bin/bash
set -euo pipefail
ROOT=/nfs/work/researcher/ZhouN12KKOPE_20261002_cpu
CODE=$ROOT/code
PKG=/nfs/work/researcher/Zhou_v0.0.3_so5n11_epyc64_gstar_20260924/FuzzifiED.jl
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
export PYTHON=/cluster/releases/current/software/python/3.13.15/bin/python3
export PYTHONPATH=$ROOT/runtime/python_deps
SOURCE=$ROOT/inputs/source
POST=$ROOT/results/full_post
HALF=$ROOT/checkpoints/half
export JULIA_DEPOT_PATH=$ROOT/depot:/nfs/work/researcher/ZhouN12KKOPE_20261002/depot:/nfs/work/researcher/ZhouN12FreezePilot_20261001_retry2/depot:/nfs/work/researcher/Zhou_v0.0.1/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot
export JULIA_PKG_PRECOMPILE_AUTO=0
export ZHOU_UPSTREAM_ARCHIVE=/nfs/work/researcher/Zhou_v0.0.1/upstream/FuzzifiED-877d1403f97a7044645af48df5caa8cd0e211a8a.tar.gz
export ZHOU_CHECK_H_RESIDUAL=1 SO5_SEG_CACHE_MIB=256
unset ZHOU_STOP_AFTER_BLOCKS POSTPROCESS_EXPECTED_G POSTPROCESS_TARGET_ROOT POSTPROCESS_L3_ROOT
stage() {
    local label=$1;shift
    python3 "$CODE/monitor_resources.py" 1350 "$ROOT/telemetry/${SLURM_JOB_ID}-${label}" -- \
      python3 "$CODE/launch_xeon96_physical.py" "$JULIA" --startup-file=no --project="$PKG" --threads=96 "$@"
}
echo "BEGIN UTC=$(date -u +%FT%TZ) job=$SLURM_JOB_ID N12 g=0.9753477137817606 NO_TUNING"
bash "$CODE/smoke_all.sh" "$ROOT" "$PKG" "$JULIA" > "$ROOT/results/smoke-${SLURM_JOB_ID}.log" 2>&1
unset POSTPROCESS_EXPECTED_G POSTPROCESS_TARGET_ROOT POSTPROCESS_L3_ROOT
# Measured on this same node and these actual N12 segment bases in dependency job.
nt=$(cat "$ROOT/results/thread_benchmark/selected_threads.txt")
case "$nt" in 1|4|8|16|32|64) ;; *) echo 'Invalid measured BLAS setting';exit 65;; esac
export OPENBLAS_NUM_THREADS=$nt OMP_NUM_THREADS=1 MKL_NUM_THREADS=$nt
echo "MEASURED_CONSTRUCTION_BLAS_THREADS=$nt; composite matvec retains its frozen BLAS1 policy"
stage initial_post "$CODE/run_n12_postprocess.jl" 12 "$SOURCE" "$ROOT/results/initial_post" 96
"$PYTHON" "$CODE/verify_postprocess.py" "$ROOT/results/initial_post" --output "$ROOT/results/initial_post/independent_audit.json"

export ZHOU_BLOCKS=s0_s0_L0,s0_s0_L1,s0_s0_L2,s0_s0_L3,s0_s1_L0,s0_s1_L1,s0_s1_L2
passed=0
for nev in 24 40; do
    TARGET=$ROOT/checkpoints/targets_k$nev
    mkdir -p "$TARGET"
    if [[ ! -d "$TARGET/segment_spaces.ckpt" ]]; then cp -al "$SOURCE/segment_spaces.ckpt" "$TARGET/segment_spaces.ckpt"; fi
    stage "targets_k$nev" "$CODE/run_so5_resume.jl" 12 0.9753477137817606 "$nev" "$TARGET" 3 1e-8
    set +e
    stage "target_audit_k$nev" "$CODE/audit_targets.jl" "$SOURCE" "$TARGET"
    rc=$?
    set -e
    if [[ $rc == 0 ]]; then passed=1;break;fi
    [[ $rc == 32 ]] || exit "$rc"
done
[[ $passed == 1 ]] || { echo 'Target windows still insufficient at k40';exit 32; }
printf '%s\n' "$TARGET" > "$ROOT/results/selected_target_root.txt"
export POSTPROCESS_TARGET_ROOT=$TARGET
stage complete_post "$CODE/run_n12_postprocess.jl" 12 "$SOURCE" "$POST" 96
stage current_kk "$CODE/current_kk.jl" 12 "$SOURCE" "$TARGET" "$POST" "$ROOT/results/current_kk" 96
"$PYTHON" "$CODE/verify_postprocess.py" "$POST" --current "$ROOT/results/current_kk" --require-all-sources --output "$ROOT/results/complete_independent_audit.json"

stage half_segments "$CODE/half_runner.jl" segments "$HALF" "$SOURCE" 96 12
stage half_L0 "$CODE/half_runner.jl" block "$HALF" "$SOURCE" 96 12 0
stage half_L1 "$CODE/half_runner.jl" block "$HALF" "$SOURCE" 96 12 1
stage half_measure "$CODE/half_runner.jl" measure "$HALF" "$SOURCE" 96 12 "$POST/normalization.toml"
"$PYTHON" "$CODE/final_summary.py" "$ROOT"
echo "END UTC=$(date -u +%FT%TZ) FIXED_G_NUMERICAL_PIPELINE_COMPLETE"
