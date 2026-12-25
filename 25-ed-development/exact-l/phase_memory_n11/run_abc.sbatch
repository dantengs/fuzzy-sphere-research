#!/bin/bash
# Submit only after N4/N6 A/B/C gates pass and the parent task releases N11.
#SBATCH --partition=long
#SBATCH --nodelist=example-node-384-4
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=256
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --mem=0
#SBATCH --time=0-08:00:00
#SBATCH --job-name=ZhouN11PhaseABC
set -euo pipefail

: "${PHASE_STAGE_ROOT:?set remote staging root}"
: "${PHASE_TILED_PACKAGE:?set copied tiled FuzzifiED package root}"
: "${PHASE_HARNESS_SHA:?set approved phase_pair.jl SHA-256}"

PROD=/nfs/work/researcher/Zhou_v0.0.3_so5n11_epyc64_gstar_20260924
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
ORIGINAL_PACKAGE="$PROD/FuzzifiED.jl"
SEGMENT="$PROD/checkpoints/n11_gstar_k40/segment_spaces.ckpt"
LAUNCH="$PROD/scripts/launch_epyc64_physical.py"
HARNESS="$PHASE_STAGE_ROOT/phase_pair.jl"
RESULTS="$PHASE_STAGE_ROOT/results/n11_${SLURM_JOB_ID}"

test "$(sha256sum "$HARNESS" | cut -d' ' -f1)" = "$PHASE_HARNESS_SHA"
test "$(sha256sum "$PROD/scripts/run_so5_resume.jl" | cut -d' ' -f1)" = \
  83f127cd2994b7520a73acecdac11b3f17cac979a48c84df9e3e57e492747aaf
test "$(sha256sum "$PROD/scripts/so5_c2_density_phase.jl" | cut -d' ' -f1)" = \
  3a92964f877d23dce7b59d15865c969091f92e81cec0383c40dd674c887fcc75
test "$(sha256sum "$LAUNCH" | cut -d' ' -f1)" = \
  d52af663c936d899ffe014c894cd26580d1801f0bfedc04ff02821fe005b131e
test "$(sha256sum "$SEGMENT/payload.jls" | cut -d' ' -f1)" = \
  1c502da9c71827746a4a3783976461554b0010bfabdd373b5dc812e5cecd8cb5
test "$(cat "$SEGMENT/sha256.txt")" = \
  1c502da9c71827746a4a3783976461554b0010bfabdd373b5dc812e5cecd8cb5

export JULIA_DEPOT_PATH="$PROD/depot:/nfs/work/researcher/Zhou_v0.0.1/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export JULIA_PKG_PRECOMPILE_AUTO=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export PHASE_EXPECT_THREADS=64 PHASE_EXPECT_BLAS_THREADS=1
export PHASE_FROZEN_ROOT="$PROD"
export PHASE_EXPECT_SEGMENT_SHA=1c502da9c71827746a4a3783976461554b0010bfabdd373b5dc812e5cecd8cb5

mkdir -p "$RESULTS"
echo "UTC_START=$(date -u +%FT%TZ) NODE=$(hostname) JOB=$SLURM_JOB_ID"
echo "HARNESS_SHA256=$PHASE_HARNESS_SHA SEGMENT_SHA256=$PHASE_EXPECT_SEGMENT_SHA"
for variant in A B C; do
  case "$variant" in
    A) mode=baseline; package="$ORIGINAL_PACKAGE"; unset PHASE_INPUT_VECTOR PHASE_ALLOW_TILED_PACKAGE || true ;;
    B) mode=phased; package="$ORIGINAL_PACKAGE"; export PHASE_INPUT_VECTOR="$RESULTS/A/psi.f64"; unset PHASE_ALLOW_TILED_PACKAGE || true ;;
    C) mode=phased; package="$PHASE_TILED_PACKAGE"; export PHASE_INPUT_VECTOR="$RESULTS/A/psi.f64"; export PHASE_ALLOW_TILED_PACKAGE=1 ;;
  esac
  echo "VARIANT_START=$variant UTC=$(date -u +%FT%TZ)"
  if [[ -x /usr/bin/time ]]; then
    /usr/bin/time -v -o "$RESULTS/time-$variant.txt" \
      python3 "$LAUNCH" "$JULIA" --startup-file=no \
      --project="$package" --threads=64 "$HARNESS" \
      "$mode" 11 0.9753477137817606 1 2 2 "$SEGMENT" "$RESULTS/$variant"
  else
    printf 'GNU time unavailable on %s; use receipt VmHWM and stage telemetry.\n' "$(hostname)" > "$RESULTS/time-$variant.txt"
    TIMEFORMAT='Bash elapsed=%3R user=%3U sys=%3S'
    time python3 "$LAUNCH" "$JULIA" --startup-file=no \
      --project="$package" --threads=64 "$HARNESS" \
      "$mode" 11 0.9753477137817606 1 2 2 "$SEGMENT" "$RESULTS/$variant"
  fi
  echo "VARIANT_DONE=$variant UTC=$(date -u +%FT%TZ)"
done
python3 "$PHASE_STAGE_ROOT/compare_vectors.py" \
  "$RESULTS/A" "$RESULTS/B" "$RESULTS/C" > "$RESULTS/comparison.json"
echo "UTC_END=$(date -u +%FT%TZ)"
