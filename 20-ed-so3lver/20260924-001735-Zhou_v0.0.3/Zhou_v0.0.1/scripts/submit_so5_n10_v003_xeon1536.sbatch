#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodelist=xeon8488c-1536-0
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=96
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --mem=0
#SBATCH --time=2-00:00:00
#SBATCH --job-name=ZhouSO5N10V003
#SBATCH --output=/nfs/work/researcher/Zhou_v0.0.3_so5n10_20260923/results/n10-%j.out
#SBATCH --error=/nfs/work/researcher/Zhou_v0.0.3_so5n10_20260923/results/n10-%j.err
set -euo pipefail

ROOT=/nfs/work/researcher/Zhou_v0.0.3_so5n10_20260923
PKG="$ROOT/FuzzifiED.jl"
RUNNER="$ROOT/scripts/run_so5_resume.jl"
CHECKPOINT="$ROOT/checkpoints/n10_g0p9437_k32"
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
test "$(sha256sum "$PKG/src/so3lver/core/comp_operator.jl" | cut -d' ' -f1)" = 192f119b53be56e71b0e2069b149779e08f2fc70e9a00cd0373e8cbebaf9e0da
test -f "$RUNNER"
test -f "$ROOT/scripts/segment_operator_row_cache.jl"
test -f "$ROOT/scripts/so5_c2_density_phase.jl"
test -f "$ROOT/scripts/launch_xeon96_physical.py"

export JULIA_DEPOT_PATH="$ROOT/depot:/nfs/work/researcher/Zhou_v0.0.1/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export JULIA_PKG_PRECOMPILE_AUTO=0
export OPENBLAS_NUM_THREADS=16
export OMP_NUM_THREADS=1
export ZHOU_UPSTREAM_ARCHIVE=/nfs/work/researcher/Zhou_v0.0.1/upstream/FuzzifiED-877d1403f97a7044645af48df5caa8cd0e211a8a.tar.gz
export ZHOU_CHECK_H_RESIDUAL=1
export SO5_SEG_CACHE_MIB=256

echo "UTC_START=$(date -u +%FT%TZ) NODE=$(hostname) JOB=$SLURM_JOB_ID"
echo "N=10 U=1 V/U=0.9437 NEV=32 BLOCKS=${ZHOU_BLOCKS:-all} JULIA_THREADS=96 BLAS_THREADS=16"
echo "COMP_SOURCE_SHA=192f119b53be56e71b0e2069b149779e08f2fc70e9a00cd0373e8cbebaf9e0da"
sha256sum "$RUNNER" "$ROOT/scripts/segment_operator_row_cache.jl" "$ROOT/scripts/so5_c2_density_phase.jl"
mkdir -p "$CHECKPOINT" "$ROOT/results" "$ROOT/depot"
exec 9>"$ROOT/n10.lock"
flock -n 9 || { echo "Another N10 job owns the checkpoint directory" >&2; exit 73; }
cd "$ROOT"
command=(python3 "$ROOT/scripts/launch_xeon96_physical.py" \
  "$JULIA" --startup-file=no --project="$PKG" --threads=96 \
  "$RUNNER" 10 0.9437 32 "$CHECKPOINT" 2 1e-8)
if [[ -x /usr/bin/time ]]; then
  /usr/bin/time -v -o "$ROOT/results/time-${SLURM_JOB_ID}.txt" "${command[@]}"
else
  "${command[@]}"
fi
echo "UTC_END=$(date -u +%FT%TZ)"
