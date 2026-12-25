#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodelist=example-node-384-1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --mem=256G
#SBATCH --time=04:00:00
#SBATCH --job-name=ZhouT11Int
#SBATCH --output=/nfs/work/researcher/ZhouTensorOPE_N11_20260924/results/n11-integer-%j.out
#SBATCH --error=/nfs/work/researcher/ZhouTensorOPE_N11_20260924/results/n11-integer-%j.err
set -euo pipefail

ROOT=/nfs/work/researcher/ZhouTensorOPE_N11_20260924
FREEZE=/nfs/work/researcher/Zhou_v0.0.3_so5n11_epyc64_gstar_20260924
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
export JULIA_DEPOT_PATH="$FREEZE/depot:/nfs/work/researcher/Zhou_v0.0.3_so5n10_20260923/depot:/nfs/work/researcher/Zhou_v0.0.1/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export JULIA_PKG_PRECOMPILE_AUTO=0
export OPENBLAS_NUM_THREADS=8
export OMP_NUM_THREADS=1
export ZHOU_TENSOR_TERMS="$ROOT/scripts/tensor_local_terms_v9.jl"
OUT="$ROOT/results/integer"
mkdir -p "$OUT"
test ! -e "$OUT/n11_integer_tensor.csv"
test "$(sha256sum "$FREEZE/FuzzifiED.jl/src/so3lver/core/comp_operator.jl" | cut -d' ' -f1)" = 192f119b53be56e71b0e2069b149779e08f2fc70e9a00cd0373e8cbebaf9e0da
echo "UTC_START=$(date -u +%FT%TZ) NODE=$(hostname) JOB=$SLURM_JOB_ID"
sha256sum "$ZHOU_TENSOR_TERMS" "$ROOT/scripts/tensor_n11_integer.jl"
/usr/bin/time -v "$JULIA" --startup-file=no --project="$FREEZE/FuzzifiED.jl" --threads=64 \
 "$ROOT/scripts/tensor_n11_integer.jl" \
 "$FREEZE/checkpoints/n11_gstar_k40" "$OUT" 64
sha256sum "$OUT/n11_integer_tensor.csv"
echo "UTC_END=$(date -u +%FT%TZ)"
