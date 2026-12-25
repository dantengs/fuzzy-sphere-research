#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --mem=16G
#SBATCH --time=00:20:00
#SBATCH --job-name=ZhouSegCacheN3
#SBATCH --output=/nfs/work/researcher/ZhouSegCache_v0.0.1/test-%j.out
#SBATCH --error=/nfs/work/researcher/ZhouSegCache_v0.0.1/test-%j.err
set -euo pipefail
SOURCE=/nfs/work/researcher/Zhou_v0.0.1
TEST=/nfs/work/researcher/ZhouSegCache_v0.0.1
export JULIA_DEPOT_PATH="$SOURCE/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export JULIA_PKG_PRECOMPILE_AUTO=0
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
cd "$TEST"
/cluster/releases/current/software/julia/1.11.7/bin/julia \
  --startup-file=no --project="$SOURCE/upstream/FuzzifiED.jl" --threads=2 \
  "$TEST/test_segment_operator_row_cache.jl"
