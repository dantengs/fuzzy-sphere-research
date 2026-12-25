#!/bin/bash
set -euo pipefail
source /nfs/work/researcher/Zhou005_N12Extended_20261010/deploy/environment.sh
export EXT_OPE_RANK2=1
export OPENBLAS_NUM_THREADS=2 TUNED_BUILD_NATIVE=2 TUNED_BUILD_BLAS=2
export TUNED_LOWN_SMOKE=1 TUNED_POSTPROCESS_PROFILE=$SOURCE_ROOT/smoke/profile.toml
"$JULIA" --startup-file=no --project="$ROOT/FuzzifiED.jl" --threads=4 \
 "$ROOT/ope/extended_ope.jl" 6 "$SOURCE_ROOT/smoke/integer_N6" \
 "$SOURCE_ROOT/smoke/results/full_post" "$ROOT/smoke/ope_N6" 2
"$PYTHON" "$ROOT/ope/verify_extended.py" "$ROOT/smoke/ope_N6" \
 "$SOURCE_ROOT/smoke/integer_N6" "$SOURCE_ROOT/smoke/results/full_post" --allow-low-n
unset TUNED_LOWN_SMOKE
export TUNED_POSTPROCESS_PROFILE=$ROOT/reference/profile.toml
export OPENBLAS_NUM_THREADS=64 TUNED_BUILD_NATIVE=8 TUNED_BUILD_BLAS=64
"$PYTHON" "$ROOT/deploy/physical_affinity.py" 96 \
 "$JULIA" --startup-file=no --project="$ROOT/FuzzifiED.jl" --threads=96 \
 "$ROOT/ope/extended_ope.jl" 12 "$SPECTRUM_ROOT" \
 "$ROOT/inputs/full_post" "$ROOT/results/extended_ope" 64
"$PYTHON" "$ROOT/ope/verify_extended.py" "$ROOT/results/extended_ope" \
 "$SPECTRUM_ROOT" "$ROOT/inputs/full_post"
echo EXTENDED_OPE_AND_INDEPENDENT_REPLAY_COMPLETE
