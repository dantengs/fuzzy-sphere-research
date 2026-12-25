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
#SBATCH --time=00:20:00
#SBATCH --job-name=ZhouN10TermsAB
#SBATCH --output=/nfs/work/researcher/ZhouTermsMapReduce_N10_20260923_51f83cd/results/slurm-%j.out
#SBATCH --error=/nfs/work/researcher/ZhouTermsMapReduce_N10_20260923_51f83cd/results/slurm-%j.err
set -euo pipefail

ROOT=/nfs/work/researcher/ZhouTermsMapReduce_N10_20260923_51f83cd
BASE=/nfs/work/researcher/ZhouSO5DQCP_N10_original_20260923
export JULIA_DEPOT_PATH="$ROOT/depot:$BASE/depot:/nfs/work/researcher/Zhou_v0.0.1/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export JULIA_PKG_PRECOMPILE_AUTO=0
export OPENBLAS_NUM_THREADS=16
export OMP_NUM_THREADS=1
export BENCH_BLAS_THREADS=16

echo "UTC_START=$(date -u +%FT%TZ) NODE=$(hostname) JOB=$SLURM_JOB_ID"
echo "N=10 SO5 DQCP construction only; no segment basis, Hamiltonian matrix, or eigensolve"
echo "JULIA_THREADS=96 BLAS_THREADS=16 SLURM_CPUS_PER_TASK=$SLURM_CPUS_PER_TASK"
sha256sum "$ROOT/original/FuzzifiED.jl/src/core/term.jl" "$ROOT/patched/FuzzifiED.jl/src/core/term.jl" "$ROOT/bench_n10_model_construction.jl"

for variant in original patched; do
    pkg="$ROOT/$variant/FuzzifiED.jl"
    export BENCH_VARIANT="$variant"
    echo "VARIANT_START=$variant UTC=$(date -u +%FT%TZ)"
    /usr/bin/time -v -o "$ROOT/results/time-${SLURM_JOB_ID}-$variant.txt" \
      python3 "$ROOT/launch_xeon96_physical.py" \
      /cluster/releases/current/software/julia/1.11.7/bin/julia \
      --startup-file=no --project="$pkg" --threads=96 \
      "$ROOT/bench_n10_model_construction.jl" \
      > "$ROOT/results/${SLURM_JOB_ID}-$variant.tsv" \
      2> "$ROOT/results/${SLURM_JOB_ID}-$variant.err"
    echo "VARIANT_END=$variant UTC=$(date -u +%FT%TZ)"
done
echo "UTC_END=$(date -u +%FT%TZ)"
