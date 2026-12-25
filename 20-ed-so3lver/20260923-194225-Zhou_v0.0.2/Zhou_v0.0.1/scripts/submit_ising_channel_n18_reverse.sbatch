#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodelist=epyc7j13-256-0
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --mem=32G
#SBATCH --time=00:30:00
#SBATCH --job-name=ZhouIsingRev
#SBATCH --output=/nfs/work/researcher/zhou_ising_channel_20260923/reverse-%j.out
#SBATCH --error=/nfs/work/researcher/zhou_ising_channel_20260923/reverse-%j.err
set -euo pipefail

ROOT=/nfs/work/researcher/Zhou_v0.0.1
RUN_DIR=/nfs/work/researcher/zhou_ising_channel_20260923
PINNED_PACKAGE="$ROOT/upstream/FuzzifiED.jl"
CHANNEL_PACKAGE="$RUN_DIR/FuzzifiED_channel.jl"

export JULIA_DEPOT_PATH="$ROOT/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export JULIA_PKG_PRECOMPILE_AUTO=0
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export ZHOU_BLAS_THREADS=1
export SO3LVER_ROOT="$ROOT"
export SO3LVER_NPROBE=30
export SO3LVER_WORKERS=64

for variant in channel pinned; do
  if [[ "$variant" == pinned ]]; then
    package="$PINNED_PACKAGE"
  else
    package="$CHANNEL_PACKAGE"
  fi
  export SO3LVER_SOURCE="$package/src/FuzzifiED.jl"
  /cluster/releases/current/software/julia/1.11.7/bin/julia \
    --startup-file=no --project="$package" --threads=64 \
    "$RUN_DIR/benchmark_ising_channel.jl" \
    "$RUN_DIR/ising_n18_${variant}_t64_reverse.toml"
done
