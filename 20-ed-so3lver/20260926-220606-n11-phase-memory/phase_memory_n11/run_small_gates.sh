#!/bin/bash
# Execute on ResearchCluster after upload, before the N11 production experiment.
set -euo pipefail
: "${PHASE_STAGE_ROOT:?set remote staging root}"
: "${PHASE_TILED_PACKAGE:?set copied tiled FuzzifiED package root}"
PROD=/nfs/work/researcher/Zhou_v0.0.3_so5n11_epyc64_gstar_20260924
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
PKG="$PROD/FuzzifiED.jl"
export JULIA_DEPOT_PATH="$PROD/depot:/nfs/work/researcher/Zhou_v0.0.1/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export JULIA_PKG_PRECOMPILE_AUTO=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export PHASE_EXPECT_THREADS=4 PHASE_EXPECT_BLAS_THREADS=1
export PHASE_FROZEN_ROOT="$PROD"
ROOT="$PHASE_STAGE_ROOT/results/small_gates"
mkdir -p "$ROOT"
for n in 4 6; do
  "$JULIA" --startup-file=no --project="$PKG" --threads=4 \
    "$PHASE_STAGE_ROOT/make_small_segment_checkpoint.jl" "$n" "$ROOT/n$n-segment"
  segment="$ROOT/n$n-segment"
  for variant in A B C; do
    case "$variant" in
      A) mode=baseline; package="$PKG"; unset PHASE_INPUT_VECTOR PHASE_ALLOW_TILED_PACKAGE || true ;;
      B) mode=phased; package="$PKG"; export PHASE_INPUT_VECTOR="$ROOT/n$n-A/psi.f64"; unset PHASE_ALLOW_TILED_PACKAGE || true ;;
      C) mode=phased; package="$PHASE_TILED_PACKAGE"; export PHASE_INPUT_VECTOR="$ROOT/n$n-A/psi.f64"; export PHASE_ALLOW_TILED_PACKAGE=1 ;;
    esac
    "$JULIA" --startup-file=no --project="$package" --threads=4 \
      "$PHASE_STAGE_ROOT/phase_pair.jl" "$mode" "$n" 0.9437 0 0 0 \
      "$segment" "$ROOT/n$n-$variant"
  done
  python3 "$PHASE_STAGE_ROOT/compare_vectors.py" \
    "$ROOT/n$n-A" "$ROOT/n$n-B" "$ROOT/n$n-C" > "$ROOT/n$n-comparison.json"
done
