#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodelist=example-node-384-2
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --mem=192G
#SBATCH --time=04:00:00
#SBATCH --job-name=ZhouTensorN10
#SBATCH --output=/nfs/work/researcher/ZhouTensorOPE_v003_20260924/results/n10-pilot-%j.out
#SBATCH --error=/nfs/work/researcher/ZhouTensorOPE_v003_20260924/results/n10-pilot-%j.err
set -euo pipefail

ROOT=/nfs/work/researcher/ZhouTensorOPE_v003_20260924
FREEZE=/nfs/work/researcher/Zhou_v0.0.3_so5n10_20260923
HALF=/nfs/work/researcher/ZhouOPE_v003_20260924/checkpoints/n10_half_weight11
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
export JULIA_DEPOT_PATH="$FREEZE/depot:/nfs/work/researcher/Zhou_v0.0.1/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export JULIA_PKG_PRECOMPILE_AUTO=0
export OPENBLAS_NUM_THREADS=8
export OMP_NUM_THREADS=1
export ZHOU_TENSOR_TERMS="$ROOT/scripts/tensor_local_terms_v9.jl"
OUT="$ROOT/results/n10_pilot"
mkdir -p "$OUT"
test ! -e "$OUT/n10_tensor_pilot.csv"
test "$(sha256sum "$FREEZE/FuzzifiED.jl/src/so3lver/core/comp_operator.jl" | cut -d' ' -f1)" = 192f119b53be56e71b0e2069b149779e08f2fc70e9a00cd0373e8cbebaf9e0da
echo "UTC_START=$(date -u +%FT%TZ) NODE=$(hostname) JOB=$SLURM_JOB_ID"
sha256sum "$ZHOU_TENSOR_TERMS" "$ROOT/scripts/tensor_n10_checkpointed.jl"
/usr/bin/time -v "$JULIA" --startup-file=no --project="$FREEZE/FuzzifiED.jl" --threads=32 \
 "$ROOT/scripts/tensor_n10_checkpointed.jl" \
 "$FREEZE/checkpoints/n10_g0p9437_k32" "$HALF" "$OUT" 32
sha256sum "$OUT/n10_tensor_pilot.csv"
echo "UTC_END=$(date -u +%FT%TZ)"
