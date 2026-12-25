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
#SBATCH --time=4-00:00:00
#SBATCH --job-name=ZhouSO5N11G
#SBATCH --output=/nfs/work/researcher/Zhou_v0.0.3_so5n11_20260924/results/g-seed-%j.out
#SBATCH --error=/nfs/work/researcher/Zhou_v0.0.3_so5n11_20260924/results/g-seed-%j.err
set -euo pipefail

ROOT=/nfs/work/researcher/Zhou_v0.0.3_so5n11_20260924
PKG="$ROOT/FuzzifiED.jl"
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
SCAN="$ROOT/scripts/run_so5_g_scan.jl"
CONFIG="$ROOT/scripts/so5_g_scan_n11_seed.toml"
OUT="$ROOT/results/g-seed-n11.toml"

test "$(sha256sum "$PKG/src/so3lver/core/comp_operator.jl" | cut -d' ' -f1)" = 192f119b53be56e71b0e2069b149779e08f2fc70e9a00cd0373e8cbebaf9e0da
test "$(sha256sum "$ROOT/scripts/so5_g_scan.jl" | cut -d' ' -f1)" = 502f3144ae48f393e72f7afdf48a29a26433b03ebed0f6e83de26cb6e7f0f6eb
test "$(sha256sum "$ROOT/scripts/so5_g_checkpoint.jl" | cut -d' ' -f1)" = 02abaf09cfeb120774e62fee42e511b92a2cbfb0bf780227e8f44097a76e7cce
test "$(sha256sum "$ROOT/scripts/so5_c2_density_phase.jl" | cut -d' ' -f1)" = 3a92964f877d23dce7b59d15865c969091f92e81cec0383c40dd674c887fcc75
test "$(sha256sum "$ROOT/scripts/segment_operator_row_cache.jl" | cut -d' ' -f1)" = 95f6b8cfc335ea05307e73126b73d5c6476f70214369aab338b8fb3e65a206b2
python3 "$ROOT/scripts/audit_so5_n11_anchors.py" all \
  "$ROOT/checkpoints/n11_g0p9437_k32/raw_spectrum_h.tsv" \
  "$ROOT/checkpoints/n11_g0p9437_k32/stages.tsv" \
  > "$ROOT/results/anchor-audit-before-scan-${SLURM_JOB_ID}.json"

export JULIA_DEPOT_PATH="$ROOT/depot:/nfs/work/researcher/Zhou_v0.0.1/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export JULIA_PKG_PRECOMPILE_AUTO=0
export OPENBLAS_NUM_THREADS=16
export OMP_NUM_THREADS=1

echo "UTC_START=$(date -u +%FT%TZ) NODE=$(hostname) JOB=$SLURM_JOB_ID"
echo "freeze=Zhou_v0.0.3-freeze commit=541543104f00677adcaebbd1adfd61806df92130"
echo "stage=three-anchor-g-scan N=11 grid=0.90,0.9437,0.98"
mkdir -p "$ROOT/results" "$ROOT/depot" "$ROOT/checkpoints/g_scan_points"
exec 9>"$ROOT/n11.lock"
flock -n 9 || { echo "Another N11 job owns the Xeon/checkpoint directory" >&2; exit 73; }
cd "$ROOT"
/usr/bin/time -v -o "$ROOT/results/time-${SLURM_JOB_ID}.txt" \
  python3 "$ROOT/scripts/launch_xeon96_physical.py" \
  "$JULIA" --startup-file=no --project="$PKG" --threads=96 \
  "$SCAN" "$CONFIG" "$OUT"
echo "UTC_END=$(date -u +%FT%TZ)"
