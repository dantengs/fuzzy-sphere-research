#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodelist=example-node-384-2
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --mem=128G
#SBATCH --time=00:30:00
#SBATCH --job-name=QTFourN4
#SBATCH --output=/nfs/work/researcher/ZhouTensorOPE_v003_20260924/results/four-n4-%j.out
#SBATCH --error=/nfs/work/researcher/ZhouTensorOPE_v003_20260924/results/four-n4-%j.err
set -euo pipefail

ROOT=/nfs/work/researcher/ZhouTensorOPE_v003_20260924
FREEZE=/nfs/work/researcher/Zhou_v0.0.3_so5n10_20260923
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
export JULIA_DEPOT_PATH="$FREEZE/depot:/nfs/work/researcher/Zhou_v0.0.1/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export JULIA_PKG_PRECOMPILE_AUTO=0
export OPENBLAS_NUM_THREADS=8
export OMP_NUM_THREADS=1
export ZHOU_TENSOR_TERMS="$ROOT/scripts/tensor_local_terms_v3.jl"
export DQCP_K_SOURCE=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/project/dqcp_k_projection/dqcp_k_projection.jl
N="$1"
OUT="$ROOT/results/n${N}_four_flavor_oracle_safe.csv"
test ! -e "$OUT"
echo "UTC_START=$(date -u +%FT%TZ) NODE=$(hostname) JOB=$SLURM_JOB_ID"
sha256sum "$DQCP_K_SOURCE" "$ZHOU_TENSOR_TERMS" "$ROOT/scripts/four_flavor_low_n_oracle_v5.jl"
/usr/bin/time -v "$JULIA" --startup-file=no --project="$FREEZE/FuzzifiED.jl" --threads=32 \
  "$ROOT/scripts/four_flavor_low_n_oracle_v5.jl" "$N" "$OUT" 32
sha256sum "$OUT"
echo "UTC_END=$(date -u +%FT%TZ)"
