#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --mem=16G
#SBATCH --time=00:20:00
#SBATCH --job-name=ZhouSegDQCP
#SBATCH --output=/nfs/work/researcher/zhou_segmem_20260923/downstream-%j.out
#SBATCH --error=/nfs/work/researcher/zhou_segmem_20260923/downstream-%j.err
set -euo pipefail

ROOT=/nfs/work/researcher/Zhou_v0.0.1
RUN_DIR=/nfs/work/researcher/zhou_segmem_20260923
PINNED_PACKAGE="$ROOT/upstream/FuzzifiED.jl"
INPLACE_PACKAGE="$RUN_DIR/FuzzifiED_eigen_inplace.jl"

export JULIA_DEPOT_PATH="$ROOT/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export JULIA_PKG_PRECOMPILE_AUTO=0
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export SO3LVER_BLAS_THREADS=1
export SO3LVER_ROOT="$ROOT"
export SO3LVER_NPROBE=20
export SO3LVER_OPERATOR_REBUILDS=10

export SO3LVER_SOURCE="$PINNED_PACKAGE/src/FuzzifiED.jl"
export SO3LVER_BASIS_OUTPUT="$RUN_DIR/so5_n6_segment_pinned_basis.bin"
/cluster/releases/current/software/julia/1.11.7/bin/julia \
  --startup-file=no --project="$PINNED_PACKAGE" --threads=4 \
  "$RUN_DIR/benchmark_so5_dqcp.jl" \
  "$RUN_DIR/so5_n6_segment_pinned.toml" 6 0 0 0 2

export SO3LVER_SOURCE="$INPLACE_PACKAGE/src/FuzzifiED.jl"
export SO3LVER_BASIS_OUTPUT="$RUN_DIR/so5_n6_segment_inplace_basis.bin"
/cluster/releases/current/software/julia/1.11.7/bin/julia \
  --startup-file=no --project="$INPLACE_PACKAGE" --threads=4 \
  "$RUN_DIR/benchmark_so5_dqcp.jl" \
  "$RUN_DIR/so5_n6_segment_inplace.toml" 6 0 0 0 2
