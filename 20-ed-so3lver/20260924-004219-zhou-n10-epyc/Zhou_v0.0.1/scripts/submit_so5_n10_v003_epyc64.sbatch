#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodelist=example-node-384-4
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=256
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --mem=0
#SBATCH --time=2-00:00:00
#SBATCH --job-name=ZhouN10EPYC64
#SBATCH --output=/nfs/work/researcher/Zhou_v0.0.3_n10_epyc64_20260924/results/n10-%j.out
#SBATCH --error=/nfs/work/researcher/Zhou_v0.0.3_n10_epyc64_20260924/results/n10-%j.err
set -euo pipefail

ROOT=/nfs/work/researcher/Zhou_v0.0.3_n10_epyc64_20260924
PKG="$ROOT/FuzzifiED.jl"
RUNNER="$ROOT/scripts/run_so5_resume.jl"
CHECKPOINT="$ROOT/checkpoints/n10_g0p9437_k32"
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
test "$(sha256sum "$PKG/src/so3lver/core/comp_operator.jl" | cut -d' ' -f1)" = 192f119b53be56e71b0e2069b149779e08f2fc70e9a00cd0373e8cbebaf9e0da
test "$(sha256sum "$RUNNER" | cut -d' ' -f1)" = 83f127cd2994b7520a73acecdac11b3f17cac979a48c84df9e3e57e492747aaf
test "$(sha256sum "$ROOT/scripts/segment_operator_row_cache.jl" | cut -d' ' -f1)" = 95f6b8cfc335ea05307e73126b73d5c6476f70214369aab338b8fb3e65a206b2
test "$(sha256sum "$ROOT/scripts/so5_c2_density_phase.jl" | cut -d' ' -f1)" = 3a92964f877d23dce7b59d15865c969091f92e81cec0383c40dd674c887fcc75
test "$(sha256sum /nfs/work/researcher/Zhou_v0.0.1/upstream/FuzzifiED-877d1403f97a7044645af48df5caa8cd0e211a8a.tar.gz | cut -d' ' -f1)" = f3f4dfcd18a10c908db02de809674707725b07ee111bb161c5ed4acac4753dd8

export JULIA_DEPOT_PATH="$ROOT/depot:/nfs/work/researcher/Zhou_v0.0.1/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export JULIA_PKG_PRECOMPILE_AUTO=0
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export ZHOU_UPSTREAM_ARCHIVE=/nfs/work/researcher/Zhou_v0.0.1/upstream/FuzzifiED-877d1403f97a7044645af48df5caa8cd0e211a8a.tar.gz
export ZHOU_CHECK_H_RESIDUAL=1
export SO5_SEG_CACHE_MIB=256

echo "UTC_START=$(date -u +%FT%TZ) NODE=$(hostname) JOB=$SLURM_JOB_ID"
echo "N=10 U=1 V/U=0.9437 NEV=32 BLOCKS=all JULIA_THREADS=64 BLAS_THREADS=1"
sha256sum "$RUNNER" "$ROOT/scripts/segment_operator_row_cache.jl" "$ROOT/scripts/so5_c2_density_phase.jl" "$PKG/src/so3lver/core/comp_operator.jl"
mkdir -p "$CHECKPOINT" "$ROOT/results" "$ROOT/depot"
exec 9>"$ROOT/n10.lock"
flock -n 9 || { echo "Another N10 job owns the checkpoint directory" >&2; exit 73; }
cd "$ROOT"
command=(python3 "$ROOT/scripts/launch_epyc64_physical.py" \
  "$JULIA" --startup-file=no --project="$PKG" --threads=64 \
  "$RUNNER" 10 0.9437 32 "$CHECKPOINT" 2 1e-8)
if [[ -x /usr/bin/time ]]; then
  /usr/bin/time -v -o "$ROOT/results/time-${SLURM_JOB_ID}.txt" "${command[@]}"
else
  "${command[@]}"
fi
echo "UTC_END=$(date -u +%FT%TZ)"
