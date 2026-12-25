#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodelist=example-node-384-1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --mem=320G
#SBATCH --time=04:00:00
#SBATCH --job-name=ZhouT11Half
#SBATCH --output=/nfs/work/researcher/ZhouTensorOPE_N11_20260924/results/n11-half-%j.out
#SBATCH --error=/nfs/work/researcher/ZhouTensorOPE_N11_20260924/results/n11-half-%j.err
set -euo pipefail

test "$#" -eq 2
HALF_SEG_SHA="$1"
HALF_EIG_SHA="$2"
ROOT=/nfs/work/researcher/ZhouTensorOPE_N11_20260924
FREEZE=/nfs/work/researcher/Zhou_v0.0.3_so5n11_epyc64_gstar_20260924
HALF=/nfs/work/researcher/ZhouOPE_N11_phi_20260924/checkpoints/n11_half_weight11
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
export JULIA_DEPOT_PATH="$FREEZE/depot:/nfs/work/researcher/Zhou_v0.0.3_so5n10_20260923/depot:/nfs/work/researcher/Zhou_v0.0.1/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export JULIA_PKG_PRECOMPILE_AUTO=0
export OPENBLAS_NUM_THREADS=8
export OMP_NUM_THREADS=1
export TENSOR_N11_THREADS=64
export ZHOU_TENSOR_TERMS="$ROOT/scripts/tensor_local_terms_v9.jl"
export ODD_N5_RECEIPT="$ROOT/results/odd_n5/odd_n5_parity_matrix_gate.csv"
export HALF_PARITY_RECEIPT=/nfs/work/researcher/ZhouOPE_N11_phi_20260924/results/n11_half_parity_L0.csv
INT_CSV="$ROOT/results/integer/n11_integer_tensor.csv"
OUT="$ROOT/results/complete"
test -f "$INT_CSV"
test "$(sha256sum "$ODD_N5_RECEIPT" | cut -d' ' -f1)" = 6bd56cb9f9a74beac2e9ecb132fbce56707db3abf8d3b050e288624224c8d0d6
test "$(sha256sum "$HALF_PARITY_RECEIPT" | cut -d' ' -f1)" = 11e3c3b29843a64209ae8a89001b90938ae1d4b374154e26e8601d3b5195b546
test "$(sha256sum "$HALF/segment.ckpt/payload.jls" | cut -d' ' -f1)" = "$HALF_SEG_SHA"
test "$(sha256sum "$HALF/blocks/L0/eig.ckpt/payload.jls" | cut -d' ' -f1)" = "$HALF_EIG_SHA"
mkdir -p "$OUT"
test ! -e "$OUT/n11_tensor_complete.csv"
echo "UTC_START=$(date -u +%FT%TZ) NODE=$(hostname) JOB=$SLURM_JOB_ID"
sha256sum "$ZHOU_TENSOR_TERMS" "$ROOT/scripts/tensor_n11_integer.jl" "$ROOT/scripts/tensor_n11_half_complete_v3.jl" "$INT_CSV" "$ODD_N5_RECEIPT" "$HALF_PARITY_RECEIPT"
/usr/bin/time -v "$JULIA" --startup-file=no --project="$FREEZE/FuzzifiED.jl" --threads=64 \
 "$ROOT/scripts/tensor_n11_half_complete_v3.jl" \
 "$FREEZE/checkpoints/n11_gstar_k40" "$HALF" "$INT_CSV" "$OUT" \
 "$HALF_SEG_SHA" "$HALF_EIG_SHA"
sha256sum "$OUT/n11_tensor_complete.csv"
echo "UTC_END=$(date -u +%FT%TZ)"
