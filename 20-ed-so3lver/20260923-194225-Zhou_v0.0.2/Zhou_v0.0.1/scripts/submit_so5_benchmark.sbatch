#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --mem=16G
#SBATCH --time=00:20:00
#SBATCH --job-name=ZhouSO5N4
#SBATCH --output=/nfs/work/researcher/zhou_so5_bench_20260923/so5-%j.out
#SBATCH --error=/nfs/work/researcher/zhou_so5_bench_20260923/so5-%j.err
set -euo pipefail

ROOT=/nfs/work/researcher/Zhou_v0.0.1
RUN_DIR=/nfs/work/researcher/zhou_so5_bench_20260923
PACKAGE_ROOT=${SO3LVER_PACKAGE_ROOT:-$ROOT/upstream/FuzzifiED.jl}
VARIANT=${SO3LVER_VARIANT:-baseline}
export JULIA_DEPOT_PATH="$ROOT/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export JULIA_PKG_PRECOMPILE_AUTO=0
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export SO3LVER_ROOT="$ROOT"
export SO3LVER_BLAS_THREADS=1
export SO3LVER_NPROBE=${SO3LVER_NPROBE:-10}
export SO3LVER_OPERATOR_REBUILDS=${SO3LVER_OPERATOR_REBUILDS:-10}
export SO3LVER_SOURCE="$PACKAGE_ROOT/src/FuzzifiED.jl"
N=${SO3LVER_N:-4}
JULIA_THREADS=${SO3LVER_THREADS:-4}

/cluster/releases/current/software/julia/1.11.7/bin/julia \
  --startup-file=no --project="$PACKAGE_ROOT" --threads="$JULIA_THREADS" \
  "$RUN_DIR/benchmark_so5_dqcp.jl" "$RUN_DIR/so5_n${N}_s0_s0_l0_${VARIANT}.toml" \
  "$N" 0 0 0 2 ${SO3LVER_REFERENCE:+"$SO3LVER_REFERENCE"}
