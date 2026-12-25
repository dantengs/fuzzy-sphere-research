#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodelist=example-node-384-1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --mem=0
#SBATCH --time=03:00:00
#SBATCH --job-name=ZhouN10L3K32More
#SBATCH --output=/nfs/work/researcher/Zhou_v0.0.3_l3_20260924/logs/k32-more-%j.out
#SBATCH --error=/nfs/work/researcher/Zhou_v0.0.3_l3_20260924/logs/k32-more-%j.err
set -euo pipefail

BASE=/nfs/work/researcher/Zhou_v0.0.3_so5n10_20260923
ROOT=/nfs/work/researcher/Zhou_v0.0.3_l3_20260924
RUNNER="$BASE/scripts/run_so5_resume.jl"
PKG="$BASE/FuzzifiED.jl"
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
CHECKPOINT="$ROOT/checkpoints/n10_g0p9437_k32_L3"
SOURCE_SEG="$BASE/checkpoints/n10_g0p9437_k32/segment_spaces.ckpt"
DEST_SEG="$CHECKPOINT/segment_spaces.ckpt"

test -d "$SOURCE_SEG" && test -f "$SOURCE_SEG/payload.jls"
test "$(sha256sum "$SOURCE_SEG/payload.jls" | cut -d' ' -f1)" = "$(cat "$SOURCE_SEG/sha256.txt")"
test "$(sha256sum "$PKG/src/so3lver/core/comp_operator.jl" | cut -d' ' -f1)" = 192f119b53be56e71b0e2069b149779e08f2fc70e9a00cd0373e8cbebaf9e0da
mkdir -p "$CHECKPOINT" "$ROOT/logs" "$ROOT/results"
exec 9>"$ROOT/n10_l3.lock"
flock -n 9 || { echo "Another N10 L3 job owns this checkpoint" >&2; exit 73; }
if [[ ! -e "$DEST_SEG" ]]; then
  stage="$(mktemp -d "$CHECKPOINT/.pending-segment.XXXXXXXX")"
  cp -a "$SOURCE_SEG/." "$stage/"
  test "$(sha256sum "$stage/payload.jls" | cut -d' ' -f1)" = "$(cat "$stage/sha256.txt")"
  mv -T "$stage" "$DEST_SEG"
fi
test "$(sha256sum "$DEST_SEG/payload.jls" | cut -d' ' -f1)" = "$(cat "$DEST_SEG/sha256.txt")"

export JULIA_DEPOT_PATH="$ROOT/depot:/nfs/work/researcher/Zhou_v0.0.1/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export JULIA_PKG_PRECOMPILE_AUTO=0
export OPENBLAS_NUM_THREADS=16
export OMP_NUM_THREADS=1
export ZHOU_UPSTREAM_ARCHIVE=/nfs/work/researcher/Zhou_v0.0.1/upstream/FuzzifiED-877d1403f97a7044645af48df5caa8cd0e211a8a.tar.gz
export ZHOU_CHECK_H_RESIDUAL=1
export SO5_SEG_CACHE_MIB=256
export ZHOU_BLOCKS="${ZHOU_BLOCKS:-s0_s0_L3,s0_s1_L3,s0_s2_L3,s1_s1_L3,s1_s2_L3}"

echo "UTC_START=$(date -u +%FT%TZ) NODE=$(hostname) JOB=$SLURM_JOB_ID BLOCKS=$ZHOU_BLOCKS"
sha256sum "$RUNNER" "$BASE/scripts/segment_operator_row_cache.jl" "$BASE/scripts/so5_c2_density_phase.jl" "$DEST_SEG/payload.jls"
command=(python3 "$ROOT/scripts/launch_epyc_physical.py" 64 \
  "$JULIA" --startup-file=no --project="$PKG" --threads=64 \
  "$RUNNER" 10 0.9437 32 "$CHECKPOINT" 3 1e-8)
if [[ -x /usr/bin/time ]]; then
  /usr/bin/time -v -o "$ROOT/results/k32-more-time-${SLURM_JOB_ID}.txt" "${command[@]}"
else
  "${command[@]}"
fi
echo "UTC_END=$(date -u +%FT%TZ)"
