#!/bin/bash
#SBATCH --partition=long
#SBATCH --nodelist=example-node-384-4
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=256
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --mem=0
#SBATCH --time=4-00:00:00
#SBATCH --job-name=ZhouN11GStar
#SBATCH --output=/nfs/work/researcher/Zhou_v0.0.3_so5n11_epyc64_gstar_20260924/results/full-%j.out
#SBATCH --error=/nfs/work/researcher/Zhou_v0.0.3_so5n11_epyc64_gstar_20260924/results/full-%j.err
set -euo pipefail

ROOT=/nfs/work/researcher/Zhou_v0.0.3_so5n11_epyc64_gstar_20260924
SEED=/nfs/work/researcher/Zhou_v0.0.3_so5n11_epyc64_20260924
PKG="$ROOT/FuzzifiED.jl"
RUNNER="$ROOT/scripts/run_so5_resume.jl"
APPROVAL="$ROOT/approved_gstar.toml"
CHECKPOINT="$ROOT/checkpoints/n11_gstar_k40"
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia

test "$(sha256sum "$PKG/src/so3lver/core/comp_operator.jl" | cut -d' ' -f1)" = 192f119b53be56e71b0e2069b149779e08f2fc70e9a00cd0373e8cbebaf9e0da
test "$(sha256sum "$RUNNER" | cut -d' ' -f1)" = 83f127cd2994b7520a73acecdac11b3f17cac979a48c84df9e3e57e492747aaf
test "$(sha256sum "$ROOT/scripts/segment_operator_row_cache.jl" | cut -d' ' -f1)" = 95f6b8cfc335ea05307e73126b73d5c6476f70214369aab338b8fb3e65a206b2
test "$(sha256sum "$ROOT/scripts/so5_c2_density_phase.jl" | cut -d' ' -f1)" = 3a92964f877d23dce7b59d15865c969091f92e81cec0383c40dd674c887fcc75
test "$(sha256sum "$ROOT/scripts/launch_epyc64_physical.py" | cut -d' ' -f1)" = d52af663c936d899ffe014c894cd26580d1801f0bfedc04ff02821fe005b131e
test "$(sha256sum "$ROOT/scripts/n11_n12_dimensions.json" | cut -d' ' -f1)" = 8f540add93fa85404c1fe59102bb82e5929da81c8801128408b46949f15f8587
test "$(sha256sum /nfs/work/researcher/Zhou_v0.0.1/upstream/FuzzifiED-877d1403f97a7044645af48df5caa8cd0e211a8a.tar.gz | cut -d' ' -f1)" = f3f4dfcd18a10c908db02de809674707725b07ee111bb161c5ed4acac4753dd8
test -s "$APPROVAL"

export JULIA_DEPOT_PATH="$ROOT/depot:/nfs/work/researcher/Zhou_v0.0.1/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export JULIA_PKG_PRECOMPILE_AUTO=0
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export ZHOU_UPSTREAM_ARCHIVE=/nfs/work/researcher/Zhou_v0.0.1/upstream/FuzzifiED-877d1403f97a7044645af48df5caa8cd0e211a8a.tar.gz
export ZHOU_CHECK_H_RESIDUAL=1
export SO5_SEG_CACHE_MIB=256
unset ZHOU_BLOCKS ZHOU_STOP_AFTER_BLOCKS

SEG_SRC="$SEED/checkpoints/n11_g0p9437_k32/segment_spaces.ckpt"
check_segment_sha() {
  local directory="$1"
  test -s "$directory/payload.jls" && test -s "$directory/sha256.txt"
  test "$(sha256sum "$directory/payload.jls" | cut -d' ' -f1)" = "$(cat "$directory/sha256.txt")"
}
if [[ "${ZHOU_DRY_RUN:-0}" == "1" ]]; then
  G=$("$JULIA" --startup-file=no "$ROOT/scripts/verify_so5_n11_gstar.jl" "$APPROVAL")
  check_segment_sha "$SEG_SRC"
  echo "DRY_RUN_OK g=$G approval_sha256=$(sha256sum "$APPROVAL" | cut -d' ' -f1)"
  exit 0
fi

mkdir -p "$CHECKPOINT" "$ROOT/results" "$ROOT/depot"
exec 9>"$ROOT/n11-gstar.lock"
flock -n 9 || { echo "Another N11 gstar job owns the checkpoint directory" >&2; exit 73; }

# The approval binds one computed scan point, its source hash, and a separate
# branch-continuity receipt. A new approval cannot silently reuse old blocks.
G=$("$JULIA" --startup-file=no "$ROOT/scripts/verify_so5_n11_gstar.jl" "$APPROVAL")
APPROVAL_SHA=$(sha256sum "$APPROVAL" | cut -d' ' -f1)
if [[ -f "$CHECKPOINT/approved_gstar.sha256" ]]; then
  test "$(cat "$CHECKPOINT/approved_gstar.sha256")" = "$APPROVAL_SHA"
else
  printf '%s\n' "$APPROVAL_SHA" > "$CHECKPOINT/approved_gstar.sha256.tmp.$SLURM_JOB_ID"
  mv "$CHECKPOINT/approved_gstar.sha256.tmp.$SLURM_JOB_ID" "$CHECKPOINT/approved_gstar.sha256"
fi

# Segment-space metadata is g-independent. Copy only the completed,
# checksum-protected seed checkpoint; the runner validates its full metadata.
SEG_DST="$CHECKPOINT/segment_spaces.ckpt"
check_segment_sha "$SEG_SRC"
if [[ ! -e "$SEG_DST" ]]; then
  STAGING=$(mktemp -d "$CHECKPOINT/.segment-pending.XXXXXX")
  cp -a "$SEG_SRC/." "$STAGING/"
  check_segment_sha "$STAGING"
  mv "$STAGING" "$SEG_DST"
fi
check_segment_sha "$SEG_DST"

echo "UTC_START=$(date -u +%FT%TZ) NODE=$(hostname) JOB=$SLURM_JOB_ID"
echo "freeze=Zhou_v0.0.3-freeze commit=541543104f00677adcaebbd1adfd61806df92130"
echo "N=11 g=$G requested_states=40 blocks=all18 JULIA_THREADS=64 BLAS_THREADS=1"
echo "APPROVAL_SHA256=$APPROVAL_SHA SEGMENT_SHA256=$(cat "$SEG_DST/sha256.txt")"
cd "$ROOT"
/usr/bin/time -v -o "$ROOT/results/time-${SLURM_JOB_ID}.txt" \
  python3 "$ROOT/scripts/launch_epyc64_physical.py" \
  "$JULIA" --startup-file=no --project="$PKG" --threads=64 \
  "$RUNNER" 11 "$G" 40 "$CHECKPOINT" 2 1e-8
python3 "$ROOT/scripts/audit_so5_n11_full.py" \
  "$CHECKPOINT/raw_spectrum_h.tsv" "$CHECKPOINT/stages.tsv" \
  "$CHECKPOINT/coverage_h.txt" "$ROOT/scripts/n11_n12_dimensions.json" 40 \
  > "$ROOT/results/full-audit-${SLURM_JOB_ID}.json"
echo "UTC_END=$(date -u +%FT%TZ)"
