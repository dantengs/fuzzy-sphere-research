#!/bin/bash
# Optional repair, local preparation only. Do not submit unless B result warrants it.
#SBATCH --partition=long
#SBATCH --nodelist=example-node-384-4
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=256
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --mem=0
#SBATCH --time=0-04:00:00
#SBATCH --job-name=ZhouN11PhaseB2
#SBATCH --output=/nfs/work/researcher/phase_memory_n11_20260926/n11-b2-%j.out
#SBATCH --error=/nfs/work/researcher/phase_memory_n11_20260926/n11-b2-%j.err
set -euo pipefail

STAGE=/nfs/work/researcher/phase_memory_n11_20260926
PROD=/nfs/work/researcher/Zhou_v0.0.3_so5n11_epyc64_gstar_20260924
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
PKG="$PROD/FuzzifiED.jl"
SEGMENT="$PROD/checkpoints/n11_gstar_k40/segment_spaces.ckpt"
LAUNCH="$PROD/scripts/launch_epyc64_physical.py"
HARNESS="$STAGE/phase_b2.jl"
AB="$STAGE/results/n11_ab_3013"
RESULTS="$STAGE/results/n11_b2_${SLURM_JOB_ID}"
test ! -e "$RESULTS"
test "$(sha256sum "$AB/A/psi.f64" | cut -d' ' -f1)" = \
  16a868b2c0bb5d8d57f48dbc40b0d61f4aef9b16f1b8a000f1900ff5473b3ee1
test "$(sha256sum "$SEGMENT/payload.jls" | cut -d' ' -f1)" = \
  1c502da9c71827746a4a3783976461554b0010bfabdd373b5dc812e5cecd8cb5
test "$(sha256sum "$PROD/scripts/run_so5_resume.jl" | cut -d' ' -f1)" = \
  83f127cd2994b7520a73acecdac11b3f17cac979a48c84df9e3e57e492747aaf

export JULIA_DEPOT_PATH="$PROD/depot:/nfs/work/researcher/Zhou_v0.0.1/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export JULIA_PKG_PRECOMPILE_AUTO=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export PHASE_FROZEN_ROOT="$PROD"
export PHASE_EXPECT_SEGMENT_SHA=1c502da9c71827746a4a3783976461554b0010bfabdd373b5dc812e5cecd8cb5
export PHASE_EXPECT_THREADS=64 PHASE_EXPECT_BLAS_THREADS=1
export PHASE_INPUT_VECTOR="$AB/A/psi.f64"
unset PHASE_ALLOW_TILED_PACKAGE || true

mkdir -p "$RESULTS"
echo "UTC_START=$(date -u +%FT%TZ) NODE=$(hostname) JOB=$SLURM_JOB_ID"
for mode in H C2; do
  echo "MODE_START=$mode UTC=$(date -u +%FT%TZ)"
  if [[ -x /usr/bin/time ]]; then
    /usr/bin/time -v -o "$RESULTS/time-$mode.txt" \
      python3 "$LAUNCH" "$JULIA" --startup-file=no \
      --project="$PKG" --threads=64 "$HARNESS" \
      "$mode" 11 0.9753477137817606 1 2 2 "$SEGMENT" "$RESULTS/$mode"
  else
    printf 'GNU time unavailable on %s; use receipt VmHWM and stage telemetry.\n' "$(hostname)" > "$RESULTS/time-$mode.txt"
    TIMEFORMAT='Bash elapsed=%3R user=%3U sys=%3S'
    time python3 "$LAUNCH" "$JULIA" --startup-file=no \
      --project="$PKG" --threads=64 "$HARNESS" \
      "$mode" 11 0.9753477137817606 1 2 2 "$SEGMENT" "$RESULTS/$mode"
  fi
  echo "MODE_DONE=$mode UTC=$(date -u +%FT%TZ)"
done
python3 "$STAGE/compare_b2.py" "$AB/A" "$RESULTS/H" "$RESULTS/C2" \
  > "$RESULTS/comparison.json"
echo "UTC_END=$(date -u +%FT%TZ)"
