#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --mem=8G
#SBATCH --time=00:10:00
#SBATCH --job-name=ZhouSO5N8Op
#SBATCH --output=/nfs/work/researcher/zhou_so5_n8_20260923/operator-%j.out
#SBATCH --error=/nfs/work/researcher/zhou_so5_n8_20260923/operator-%j.err
set -euo pipefail

ROOT=/nfs/work/researcher/Zhou_v0.0.1
RUN_DIR=/nfs/work/researcher/zhou_so5_n8_20260923
export JULIA_DEPOT_PATH="$ROOT/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export JULIA_PKG_PRECOMPILE_AUTO=0
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export SO3LVER_ROOT="$ROOT"
export SO3LVER_SOURCE="$ROOT/upstream/FuzzifiED.jl/src/FuzzifiED.jl"
export SO3LVER_ALLOW_LARGE=1
export SO3LVER_BLAS_THREADS=1
export SO3LVER_V0=-0.8904
export SO3LVER_DRY_OPERATOR=1
export SO3LVER_BASIS_INPUT="$RUN_DIR/so5_n8_basis.bin"

/cluster/releases/current/software/julia/1.11.7/bin/julia \
  --startup-file=no --project="$ROOT/upstream/FuzzifiED.jl" --threads=4 \
  "$RUN_DIR/benchmark_so5_dqcp.jl" "$RUN_DIR/so5_n8_l2_s0s0_operator_preflight.toml" \
  8 0 0 4 2
