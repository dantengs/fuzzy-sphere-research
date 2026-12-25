#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodelist=example-node-384-1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --mem=64G
#SBATCH --time=00:30:00
#SBATCH --job-name=ZhouT5Odd
#SBATCH --output=/nfs/work/researcher/ZhouTensorOPE_N11_20260924/results/odd-n5-%j.out
#SBATCH --error=/nfs/work/researcher/ZhouTensorOPE_N11_20260924/results/odd-n5-%j.err
set -euo pipefail
ROOT=/nfs/work/researcher/ZhouTensorOPE_N11_20260924
FREEZE=/nfs/work/researcher/Zhou_v0.0.3_so5n11_epyc64_gstar_20260924
export JULIA_DEPOT_PATH="$FREEZE/depot:/nfs/work/researcher/Zhou_v0.0.3_so5n10_20260923/depot:/nfs/work/researcher/Zhou_v0.0.1/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export JULIA_PKG_PRECOMPILE_AUTO=0 OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=1
export N5_THREADS=16
export ZHOU_TENSOR_TERMS="$ROOT/scripts/tensor_local_terms_v9.jl"
export ZHOU_HALF_PROBE=/nfs/work/researcher/ZhouOPE_v003_20260924/scripts/half_sector_probe.jl
export DQCP_K_SOURCE=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/project/dqcp_k_projection/dqcp_k_projection.jl
OUT="$ROOT/results/odd_n5/odd_n5_parity_matrix_gate.csv"
mkdir -p "$(dirname "$OUT")"
test ! -e "$OUT"
echo "UTC_START=$(date -u +%FT%TZ) NODE=$(hostname) JOB=$SLURM_JOB_ID"
sha256sum "$ROOT/scripts/odd_n5_parity_matrix_gate.jl" "$ZHOU_HALF_PROBE" "$DQCP_K_SOURCE" "$ZHOU_TENSOR_TERMS"
/usr/bin/time -v /cluster/releases/current/software/julia/1.11.7/bin/julia \
 --startup-file=no --project="$FREEZE/FuzzifiED.jl" --threads=16 \
 "$ROOT/scripts/odd_n5_parity_matrix_gate.jl" "$OUT"
sha256sum "$OUT"
echo "UTC_END=$(date -u +%FT%TZ)"
