#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodelist=xeon8488c-1536-0
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=96
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --mem=0
#SBATCH --time=2-00:00:00
#SBATCH --job-name=ZhouSO5N10Orig
#SBATCH --output=/nfs/work/researcher/ZhouSO5DQCP_N10_original_20260923/results/slurm-%j.out
#SBATCH --error=/nfs/work/researcher/ZhouSO5DQCP_N10_original_20260923/results/slurm-%j.err
set -euo pipefail

ROOT=/nfs/work/researcher/ZhouSO5DQCP_N10_original_20260923
PKG="$ROOT/FuzzifiED.jl"
test "$(sha256sum "$PKG/src/so3lver/core/comp_operator.jl" | cut -d' ' -f1)" = 2ee94acd7296393f94ccdbd619f4a7507186d97b05ae14d1782425e909e0475a
test "$(sha256sum "$ROOT/run_so5_n10_original.jl" | cut -d' ' -f1)" = 42dfa67fbae57f29bf9ed0506e03f63a34185da59bc5160c4a8b1ab82209a5aa

export JULIA_DEPOT_PATH="$ROOT/depot:/nfs/work/researcher/Zhou_v0.0.1/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export JULIA_PKG_PRECOMPILE_AUTO=0
export OPENBLAS_NUM_THREADS=16
export OMP_NUM_THREADS=1

echo "UTC_START=$(date -u +%FT%TZ) NODE=$(hostname) JOB=$SLURM_JOB_ID"
echo "Norb=10 U=1 V=0.9437; Zhou original example, all (sA,sB), L=0:2, 10 requested states per block"
echo "JULIA_THREADS=96 BLAS_THREADS=16 SLURM_CPUS_PER_TASK=$SLURM_CPUS_PER_TASK"
cd "$ROOT"
/usr/bin/time -v -o "$ROOT/results/time-${SLURM_JOB_ID}.txt" \
  python3 "$ROOT/launch_xeon96_physical.py" \
  /cluster/releases/current/software/julia/1.11.7/bin/julia \
  --startup-file=no --project="$PKG" --threads=96 \
  "$ROOT/run_so5_n10_original.jl"
echo "UTC_END=$(date -u +%FT%TZ)"
