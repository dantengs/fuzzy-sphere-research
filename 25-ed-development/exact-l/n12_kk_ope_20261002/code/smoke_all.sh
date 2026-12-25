#!/bin/bash
set -euo pipefail
ROOT=${1:?}; PKG=${2:?}; JULIA=${3:?}
PYTHON=${PYTHON:?}
CODE=$ROOT/code
SOURCE=$ROOT/smoke/integer_n4
TARGET=$ROOT/smoke/targets_n4
POST=$ROOT/smoke/post_n4
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export ZHOU_CHECK_H_RESIDUAL=1 SO5_SEG_CACHE_MIB=16 POSTPROCESS_EXPECTED_G=0.9437
export ZHOU_BLOCKS=s0_s0_L0,s0_s0_L1,s0_s0_L2,s0_s1_L1
"$JULIA" --startup-file=no --project="$PKG" --threads=4 "$CODE/run_so5_resume.jl" 4 0.9437 10 "$SOURCE" 2 1e-9
mkdir -p "$TARGET"
if [[ ! -d "$TARGET/segment_spaces.ckpt" ]]; then cp -al "$SOURCE/segment_spaces.ckpt" "$TARGET/segment_spaces.ckpt"; fi
export ZHOU_BLOCKS=s0_s0_L0,s0_s0_L1,s0_s0_L2,s0_s0_L3,s0_s1_L0,s0_s1_L1,s0_s1_L2
"$JULIA" --startup-file=no --project="$PKG" --threads=4 "$CODE/run_so5_resume.jl" 4 0.9437 24 "$TARGET" 3 1e-9
"$JULIA" --startup-file=no --project="$PKG" --threads=4 "$CODE/postprocess_selftest.jl"
export POSTPROCESS_TARGET_ROOT=$TARGET
"$JULIA" --startup-file=no --project="$PKG" --threads=4 "$CODE/run_n12_postprocess.jl" 4 "$SOURCE" "$POST" 4
"$JULIA" --startup-file=no --project="$PKG" --threads=4 "$CODE/current_kk.jl" 4 "$SOURCE" "$TARGET" "$POST" "$ROOT/smoke/current_n4" 4
"$PYTHON" "$CODE/verify_postprocess.py" "$POST" --current "$ROOT/smoke/current_n4" --output "$ROOT/smoke/independent_audit.json"
"$JULIA" --startup-file=no --project="$PKG" --threads=4 "$CODE/smoke_half.jl" "$ROOT/smoke/half"
echo SMOKE_ALL_PASS
