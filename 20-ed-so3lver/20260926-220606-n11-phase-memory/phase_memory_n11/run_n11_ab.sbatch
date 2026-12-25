#!/bin/bash
# Frozen-package A/B only. C runs after its separate tile gates.
#SBATCH --partition=long
#SBATCH --nodelist=example-node-384-4
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=256
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --mem=0
#SBATCH --time=0-06:00:00
#SBATCH --job-name=ZhouN11PhaseAB
#SBATCH --output=/nfs/work/researcher/phase_memory_n11_20260926/n11-ab-%j.out
#SBATCH --error=/nfs/work/researcher/phase_memory_n11_20260926/n11-ab-%j.err
set -euo pipefail

STAGE=/nfs/work/researcher/phase_memory_n11_20260926
PROD=/nfs/work/researcher/Zhou_v0.0.3_so5n11_epyc64_gstar_20260924
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
PKG="$PROD/FuzzifiED.jl"
SEGMENT="$PROD/checkpoints/n11_gstar_k40/segment_spaces.ckpt"
LAUNCH="$PROD/scripts/launch_epyc64_physical.py"
HARNESS="$STAGE/phase_pair.jl"
COMPARATOR="$STAGE/compare_vectors.py"
RESULTS="$STAGE/results/n11_ab_${SLURM_JOB_ID}"

test ! -e "$RESULTS"
test "$(sha256sum "$HARNESS" | cut -d' ' -f1)" = d5cd0c4a0953e289a2b19b249fe3bba24305aef11f5236a3a5ce1e60795f969e
test "$(sha256sum "$COMPARATOR" | cut -d' ' -f1)" = 38b5f5af2747aa9ddb11c876d52818d0348454ce2e776fca5963efa8f770e2df
test "$(sha256sum "$PROD/scripts/run_so5_resume.jl" | cut -d' ' -f1)" = 83f127cd2994b7520a73acecdac11b3f17cac979a48c84df9e3e57e492747aaf
test "$(sha256sum "$PROD/scripts/so5_c2_density_phase.jl" | cut -d' ' -f1)" = 3a92964f877d23dce7b59d15865c969091f92e81cec0383c40dd674c887fcc75
test "$(sha256sum "$LAUNCH" | cut -d' ' -f1)" = d52af663c936d899ffe014c894cd26580d1801f0bfedc04ff02821fe005b131e
test "$(sha256sum "$SEGMENT/payload.jls" | cut -d' ' -f1)" = 1c502da9c71827746a4a3783976461554b0010bfabdd373b5dc812e5cecd8cb5
test "$(cat "$SEGMENT/sha256.txt")" = 1c502da9c71827746a4a3783976461554b0010bfabdd373b5dc812e5cecd8cb5

export JULIA_DEPOT_PATH="$PROD/depot:/nfs/work/researcher/Zhou_v0.0.1/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export JULIA_PKG_PRECOMPILE_AUTO=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export PHASE_FROZEN_ROOT="$PROD"
export PHASE_EXPECT_SEGMENT_SHA=1c502da9c71827746a4a3783976461554b0010bfabdd373b5dc812e5cecd8cb5
export PHASE_EXPECT_THREADS=64 PHASE_EXPECT_BLAS_THREADS=1
unset PHASE_ALLOW_TILED_PACKAGE PHASE_INPUT_VECTOR || true

mkdir -p "$RESULTS"
echo "UTC_START=$(date -u +%FT%TZ) NODE=$(hostname) JOB=$SLURM_JOB_ID"
echo "FROZEN_RUNNER_SHA256=83f127cd2994b7520a73acecdac11b3f17cac979a48c84df9e3e57e492747aaf"
echo "SEGMENT_SHA256=$PHASE_EXPECT_SEGMENT_SHA HARNESS_SHA256=d5cd0c4a0953e289a2b19b249fe3bba24305aef11f5236a3a5ce1e60795f969e"
for variant in A B; do
  if [[ "$variant" == A ]]; then
    mode=baseline
    unset PHASE_INPUT_VECTOR || true
  else
    mode=phased
    export PHASE_INPUT_VECTOR="$RESULTS/A/psi.f64"
  fi
  echo "VARIANT_START=$variant UTC=$(date -u +%FT%TZ)"
  if [[ -x /usr/bin/time ]]; then
    /usr/bin/time -v -o "$RESULTS/time-$variant.txt" \
      python3 "$LAUNCH" "$JULIA" --startup-file=no \
      --project="$PKG" --threads=64 "$HARNESS" \
      "$mode" 11 0.9753477137817606 1 2 2 "$SEGMENT" "$RESULTS/$variant"
  else
    printf 'GNU time unavailable on %s; use receipt VmHWM and stage telemetry.\n' "$(hostname)" > "$RESULTS/time-$variant.txt"
    TIMEFORMAT='Bash elapsed=%3R user=%3U sys=%3S'
    time python3 "$LAUNCH" "$JULIA" --startup-file=no \
      --project="$PKG" --threads=64 "$HARNESS" \
      "$mode" 11 0.9753477137817606 1 2 2 "$SEGMENT" "$RESULTS/$variant"
  fi
  echo "VARIANT_DONE=$variant UTC=$(date -u +%FT%TZ)"
done
python3 "$COMPARATOR" "$RESULTS/A" "$RESULTS/B" > "$RESULTS/comparison.json"
echo "UTC_END=$(date -u +%FT%TZ)"
