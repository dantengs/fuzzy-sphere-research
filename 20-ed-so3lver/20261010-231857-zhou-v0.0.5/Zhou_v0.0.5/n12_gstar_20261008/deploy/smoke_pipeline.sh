#!/bin/bash
set -euo pipefail
ROOT=/nfs/work/researcher/Zhou005_N12Gstar_20261008
source "$ROOT/deploy/environment.sh"
CODE=$ROOT/code
SOURCE=$ROOT/smoke/integer_N6
POST=$ROOT/smoke/results/full_post
CURRENT=$ROOT/smoke/results/current_kk
HALF=$ROOT/smoke/checkpoints/half
export TUNED_LOWN_SMOKE=1 TUNED_BUILD_NATIVE=2 TUNED_BUILD_BLAS=2 TUNED_ACTION_THREADS=2
export ZHOU_BLOCKS=s0_s0_L0,s0_s0_L1,s0_s0_L2,s0_s0_L3,s0_s1_L0,s0_s1_L1,s0_s1_L2
"$JULIA" --startup-file=no --project="$ROOT/FuzzifiED.jl" --threads=4 "$CODE/run_tuned_spectrum.jl" prepare 6 .95 24 "$SOURCE" "$ROOT/inputs/lowN/integer_N6" 4
"$JULIA" --startup-file=no --project="$ROOT/FuzzifiED.jl" --threads=4 "$CODE/run_tuned_spectrum.jl" solve 6 .95 24 "$SOURCE" "$ROOT/inputs/lowN/integer_N6" 4
"$PYTHON" "$ROOT/deploy/make_smoke_profile.py" 6 "$SOURCE" "$ROOT/smoke/profile.toml" "$CODE"
export TUNED_POSTPROCESS_PROFILE=$ROOT/smoke/profile.toml POSTPROCESS_TARGET_ROOT=$SOURCE POSTPROCESS_L3_ROOT=$SOURCE
"$JULIA" --startup-file=no --project="$ROOT/FuzzifiED.jl" --threads=4 "$CODE/tuned_audit_targets.jl" "$SOURCE" "$SOURCE"
"$JULIA" --startup-file=no --project="$ROOT/FuzzifiED.jl" --threads=4 "$CODE/tuned_postprocess.jl" 6 "$SOURCE" "$POST" 2 "$SOURCE"
"$JULIA" --startup-file=no --project="$ROOT/FuzzifiED.jl" --threads=4 "$CODE/tuned_current_kk.jl" 6 "$SOURCE" "$SOURCE" "$POST" "$CURRENT" 2
"$PYTHON" "$CODE/tuned_verify_postprocess.py" "$POST" --profile "$ROOT/smoke/profile.toml" --current "$CURRENT" --require-all-sources --output "$ROOT/smoke/results/complete_independent_audit.json"
"$JULIA" --startup-file=no --project="$ROOT/FuzzifiED.jl" --threads=4 "$CODE/half_tuned.jl" blocks 6 .95 "$HALF" "$ROOT/inputs/lowN/half_N6" "$SOURCE" 4 lowN-test
"$JULIA" --startup-file=no --project="$ROOT/FuzzifiED.jl" --threads=4 "$CODE/half_tuned.jl" measure 6 .95 "$HALF" "$ROOT/inputs/lowN/half_N6" "$SOURCE" 4 lowN-test "$POST/normalization.toml"
"$PYTHON" "$CODE/tuned_final_summary.py" "$ROOT/smoke" --profile "$ROOT/smoke/profile.toml"
echo NEW_G_LOW_N_FULL_PIPELINE_PASS
