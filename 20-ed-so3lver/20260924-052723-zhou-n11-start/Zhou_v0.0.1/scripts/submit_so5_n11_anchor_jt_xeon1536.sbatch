#!/bin/bash
#SBATCH --partition=long
#SBATCH --nodelist=xeon8488c-1536-0
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=96
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --mem=0
#SBATCH --time=2-00:00:00
#SBATCH --job-name=ZhouSO5N11JT
#SBATCH --output=/nfs/work/researcher/Zhou_v0.0.3_so5n11_20260924/results/anchor-jt-%j.out
#SBATCH --error=/nfs/work/researcher/Zhou_v0.0.3_so5n11_20260924/results/anchor-jt-%j.err
set -euo pipefail

ROOT=/nfs/work/researcher/Zhou_v0.0.3_so5n11_20260924
PKG="$ROOT/FuzzifiED.jl"
RUNNER="$ROOT/scripts/run_so5_resume.jl"
CHECKPOINT="$ROOT/checkpoints/n11_g0p9437_k32"
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia

test "$(sha256sum "$PKG/src/so3lver/core/comp_operator.jl" | cut -d' ' -f1)" = 192f119b53be56e71b0e2069b149779e08f2fc70e9a00cd0373e8cbebaf9e0da
test "$(sha256sum "$RUNNER" | cut -d' ' -f1)" = 83f127cd2994b7520a73acecdac11b3f17cac979a48c84df9e3e57e492747aaf
test "$(sha256sum "$ROOT/scripts/segment_operator_row_cache.jl" | cut -d' ' -f1)" = 95f6b8cfc335ea05307e73126b73d5c6476f70214369aab338b8fb3e65a206b2
test "$(sha256sum "$ROOT/scripts/so5_c2_density_phase.jl" | cut -d' ' -f1)" = 3a92964f877d23dce7b59d15865c969091f92e81cec0383c40dd674c887fcc75
test -f "$CHECKPOINT/segment_spaces.ckpt/payload.jls"
test -f "$CHECKPOINT/blocks/s0_s0_L0/result_h.ckpt/payload.jls"
python3 "$ROOT/scripts/audit_so5_n11_anchors.py" ground \
  "$CHECKPOINT/raw_spectrum_h.tsv" "$CHECKPOINT/stages.tsv"

export JULIA_DEPOT_PATH="$ROOT/depot:/nfs/work/researcher/Zhou_v0.0.1/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export JULIA_PKG_PRECOMPILE_AUTO=0
export OPENBLAS_NUM_THREADS=16
export OMP_NUM_THREADS=1
export ZHOU_UPSTREAM_ARCHIVE=/nfs/work/researcher/Zhou_v0.0.1/upstream/FuzzifiED-877d1403f97a7044645af48df5caa8cd0e211a8a.tar.gz
export ZHOU_CHECK_H_RESIDUAL=1
export SO5_SEG_CACHE_MIB=256
export ZHOU_BLOCKS=s0_s0_L2,s0_s1_L1

echo "UTC_START=$(date -u +%FT%TZ) NODE=$(hostname) JOB=$SLURM_JOB_ID"
echo "freeze=Zhou_v0.0.3-freeze commit=541543104f00677adcaebbd1adfd61806df92130"
echo "stage=J,T N=11 g=0.9437 nev=32 blocks=$ZHOU_BLOCKS"
mkdir -p "$CHECKPOINT" "$ROOT/results" "$ROOT/depot"
exec 9>"$ROOT/n11.lock"
flock -n 9 || { echo "Another N11 job owns the checkpoint directory" >&2; exit 73; }
cd "$ROOT"
/usr/bin/time -v -o "$ROOT/results/time-${SLURM_JOB_ID}.txt" \
  python3 "$ROOT/scripts/launch_xeon96_physical.py" \
  "$JULIA" --startup-file=no --project="$PKG" --threads=96 \
  "$RUNNER" 11 0.9437 32 "$CHECKPOINT" 2 1e-8
echo "UTC_END=$(date -u +%FT%TZ)"
