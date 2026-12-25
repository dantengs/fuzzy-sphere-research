#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodelist=epyc7j13-256-0
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --mem=16G
#SBATCH --time=00:20:00
#SBATCH --job-name=ZhouSO5Clean
#SBATCH --output=/nfs/work/researcher/zhou_so5_n8_20260923/clean-%j.out
#SBATCH --error=/nfs/work/researcher/zhou_so5_n8_20260923/clean-%j.err
set -euo pipefail

ROOT=/nfs/work/researcher/Zhou_v0.0.1
RUN_DIR=/nfs/work/researcher/zhou_so5_n8_20260923
PINNED_PACKAGE="$ROOT/upstream/FuzzifiED.jl"
CHANNEL_PACKAGE="$RUN_DIR/FuzzifiED_channel.jl"

export JULIA_DEPOT_PATH="$ROOT/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export JULIA_PKG_PRECOMPILE_AUTO=0
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export SO3LVER_ROOT="$ROOT"
export SO3LVER_ALLOW_LARGE=1
export SO3LVER_BLAS_THREADS=1
export SO3LVER_V0=-0.8904
export SO3LVER_BASIS_INPUT="$RUN_DIR/so5_n8_basis.bin"
export SO3LVER_THREAD_SWEEP=1,4,16,64
export SO3LVER_NPROBE=100
export SO3LVER_OPERATOR_REBUILDS=0
export SO3LVER_SOLVE_THREADS=16
export SO3LVER_PAYLOAD_INVENTORY=1

for variant in pinned channel; do
  if [[ "$variant" == pinned ]]; then
    package="$PINNED_PACKAGE"
    unset SO3LVER_REFERENCE || true
    unset SO3LVER_OWNER_DIAGNOSTIC || true
  else
    package="$CHANNEL_PACKAGE"
    export SO3LVER_REFERENCE="$RUN_DIR/so5_n8_l2_s0s0_pinned_clean.toml"
    export SO3LVER_OWNER_DIAGNOSTIC=1
    export SO3LVER_DIAG_WORKERS=64
  fi
  export SO3LVER_SOURCE="$package/src/FuzzifiED.jl"
  /cluster/releases/current/software/julia/1.11.7/bin/julia \
    --startup-file=no --project="$package" --threads=64 \
    "$RUN_DIR/benchmark_so5_dqcp.jl" "$RUN_DIR/so5_n8_l2_s0s0_${variant}_clean.toml" \
    8 0 0 4 16 ${SO3LVER_REFERENCE:+"$SO3LVER_REFERENCE"}
done
