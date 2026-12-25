#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodelist=example-node-384-2
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --mem=0
#SBATCH --time=1-00:00:00
#SBATCH --job-name=ZhouKKN10Upper
#SBATCH --output=/nfs/work/researcher/Zhou_v0.0.3_kk_backend_20260924/upper-%j.out
#SBATCH --error=/nfs/work/researcher/Zhou_v0.0.3_kk_backend_20260924/upper-%j.err
set -euo pipefail
BASE=/nfs/work/researcher/Zhou_v0.0.3_kk_backend_20260924
PKG=/nfs/work/researcher/Zhou_v0.0.3_so5n10_20260923/FuzzifiED.jl
SPECTRUM=/nfs/work/researcher/Zhou_v0.0.3_so5n10_20260923/checkpoints/n10_g0p9437_k32
SCALAR=$BASE/n10_pilot_phase
PARTIAL=$BASE/n10_spin2_partial
OUTPUT=$BASE/n10_spin2_upper
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
export JULIA_DEPOT_PATH=/nfs/work/researcher/Zhou_v0.0.3_so5n10_20260923/depot:/nfs/work/researcher/Zhou_v0.0.1/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot
export JULIA_PKG_PRECOMPILE_AUTO=0
export OPENBLAS_NUM_THREADS=8
export OMP_NUM_THREADS=1
test -f "$SCALAR/summary.ckpt/payload.jls"
test -f "$PARTIAL/summary.ckpt/payload.jls"
test ! -e "$OUTPUT/summary.ckpt"
mkdir -p "$OUTPUT"
echo "UTC_START=$(date -u +%FT%TZ) NODE=$(hostname) JOB=$SLURM_JOB_ID"
sha256sum "$BASE/KKProjection.jl" "$BASE/ZhouGenerator.jl" "$BASE/run_zhou_spin2_upper.jl"
/usr/bin/time -v -o "$BASE/upper-${SLURM_JOB_ID}.time" \
  "$JULIA" --startup-file=no --project="$PKG" --threads=64 \
  "$BASE/run_zhou_spin2_upper.jl" 10 "$SPECTRUM" "$SCALAR" "$PARTIAL" "$OUTPUT"
echo "UTC_END=$(date -u +%FT%TZ)"
