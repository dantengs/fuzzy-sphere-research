#!/bin/bash
# Prepared only. Runs read-only compatibility checks after Job3021 succeeds.
#SBATCH --partition=long
#SBATCH --nodelist=xeon8488c-1536-0
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=500G
#SBATCH --time=04:00:00
#SBATCH --job-name=ZhouN12SegWitness
#SBATCH --output=n12-segment-witness-%j.out
#SBATCH --error=n12-segment-witness-%j.err
set -euo pipefail
ROOT=/nfs/work/researcher/ZhouN12Resource_20260926
OLD=/nfs/work/researcher/tile_segment_n11_20260926/vendor/FuzzifiED.jl
ORIGINAL=/nfs/work/researcher/Zhou_v0.0.3_so5n11_epyc64_gstar_20260924/FuzzifiED.jl
CORRECTED=/nfs/work/researcher/tile_segment_n11_corrected_20260926/FuzzifiED.jl
SEG=$ROOT/checkpoints/n12_resource_preflight/segment_spaces.ckpt
SCRIPT=$ROOT/scripts/n12_segment_compat_witness.jl
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
: "${N12_EXPECT_SEGMENT_SHA:?approved Job3021 segment payload SHA required}"
test -x "$JULIA" && test -f "$SCRIPT"
test "$(sha256sum "$SCRIPT" | cut -d' ' -f1)" = 915c0da5c29544345d1cbf98dd10f544b7ac87e1aaa68f849f1366818141c6c2
test "$(sha256sum "$SEG/payload.jls" | cut -d' ' -f1)" = "$N12_EXPECT_SEGMENT_SHA"
test "$(cat "$SEG/sha256.txt")" = "$N12_EXPECT_SEGMENT_SHA"
test ! -e "$ROOT/compat/n12-original"
test ! -e "$ROOT/compat/n12-corrected"
export JULIA_DEPOT_PATH="$ROOT/depot:/nfs/work/researcher/Zhou_v0.0.1/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export JULIA_PKG_PRECOMPILE_AUTO=0
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
mkdir -p "$ROOT/compat"
exec 9>"$ROOT/compat/.job.lock"
flock -n 9 || { echo 'Another N12 witness job owns the output root' >&2; exit 73; }
echo "UTC_START=$(date -u +%FT%TZ) job=${SLURM_JOB_ID:-local} segment_sha=$N12_EXPECT_SEGMENT_SHA"

"$JULIA" --startup-file=no --project="$ORIGINAL" --threads=4 "$SCRIPT" \
    "$SEG" "$OLD" "$ORIGINAL" \
    8f161689bcca6482b9af367de8a1d6520bf78e851eb778bee338df57e9a8ad67 \
    5f3bfdd93049aa8a07719cef9e4057662182a6053c6b71692ff0e9903bc44d7b \
    "$N12_EXPECT_SEGMENT_SHA" \
    so3lver/core/comp_operator.jl,so3lver/core/seg_operator.jl \
    "$ROOT/compat/n12-original"
"$JULIA" --startup-file=no --project="$CORRECTED" --threads=4 "$SCRIPT" \
    "$SEG" "$OLD" "$CORRECTED" \
    8f161689bcca6482b9af367de8a1d6520bf78e851eb778bee338df57e9a8ad67 \
    e251ff71fe87586cf9cacf0a06e3a532c2f8b96b72998f8543debaeecc2153e1 \
    "$N12_EXPECT_SEGMENT_SHA" so3lver/core/comp_operator.jl \
    "$ROOT/compat/n12-corrected"
echo "UTC_END=$(date -u +%FT%TZ)"
