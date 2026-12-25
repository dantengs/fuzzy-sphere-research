#!/bin/bash
set -euo pipefail
ROOT=/nfs/work/researcher/Zhou004_N12Resume3064_20261006
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
PYTHON=/cluster/releases/current/software/python/3.13.15/bin/python3
export JULIA_DEPOT_PATH=$ROOT/depot:/nfs/work/researcher/ZhouN12KKOPE_20261002_cpu/depot:/nfs/work/researcher/ZhouN12KKOPE_20261002/depot:/nfs/work/researcher/ZhouN12FreezePilot_20261001_retry2/depot:/nfs/work/researcher/Zhou_v0.0.1/depot
export JULIA_PKG_PRECOMPILE_AUTO=0 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=2
export PYTHONPATH=/nfs/work/researcher/ZhouN12KKOPE_20261002/runtime/python_deps
unset HALF_BUILD_NATIVE HALF_BUILD_BLAS HALF_ACTION_THREADS
for n in 4 6; do
    "$JULIA" --startup-file=no --project="$ROOT/FuzzifiED.jl" --threads=4 \
      "$ROOT/code/smoke_resume.jl" "$n" "$ROOT/inputs/lowN/N$n" "$ROOT/smoke/N$n"
done
"$PYTHON" "$ROOT/code/verify_postprocess.py" "$ROOT/results/full_post" \
  --current "$ROOT/results/current_kk" --require-all-sources --output "$ROOT/results/reused_KK_reaudit.json"
export HALF_BUILD_NATIVE=8 HALF_BUILD_BLAS=64 HALF_ACTION_THREADS=64 OPENBLAS_NUM_THREADS=64 MKL_NUM_THREADS=64
stage() {
    local label=$1;shift
    python3 "$ROOT/deploy/monitor_resources.py" 1350 "$ROOT/telemetry/job${SLURM_JOB_ID}-${label}" -- \
      python3 "$ROOT/deploy/launch_xeon96_physical.py" "$JULIA" --startup-file=no --project="$ROOT/FuzzifiED.jl" --threads=96 "$@"
}
echo "BEGIN_RESUME_3064 UTC=$(date -u +%FT%TZ) g=0.9753477137817606 NO_COUPLING_TUNING ordinary_Lanczos"
stage half_L1 "$ROOT/code/half_resume.jl" L1 "$ROOT/checkpoints/half" "$ROOT/inputs/half" "$ROOT/inputs/source" "$ROOT/code/import_manifest.toml" 96
stage half_measure "$ROOT/code/half_resume.jl" measure "$ROOT/checkpoints/half" "$ROOT/inputs/half" "$ROOT/inputs/source" "$ROOT/code/import_manifest.toml" 96 "$ROOT/results/full_post/normalization.toml"
"$PYTHON" "$ROOT/code/final_summary.py" "$ROOT"
echo "N12_FIXED_G_RESUME_COMPLETE UTC=$(date -u +%FT%TZ)"
