#!/bin/bash
#SBATCH --job-name=bench_v020_n9
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=48
#SBATCH --hint=nomultithread
#SBATCH --time=02:00:00
#SBATCH --partition=normal
#SBATCH --nodelist=example-node-1536-0
#SBATCH --output=/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/results/gemini_v020_n9_bench/slurm-%j.out
#SBATCH --error=/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/results/gemini_v020_n9_bench/slurm-%j.err

set -e
DEPLOY="/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/deployments/gemini_n2b"
OUT="/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/results/gemini_v020_n9_bench"
mkdir -p "$OUT"

export JULIA_DEPOT_PATH="$DEPLOY/depot"
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OMP_NUM_THREADS=1
export JULIA_NUM_THREADS=48

JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia

python3 "$DEPLOY/cluster/measure.py" --bind-physical --output "$OUT" --cpus 48 -- \
    "$JULIA" --startup-file=no --threads=48 \
    --project="$DEPLOY" "$DEPLOY/experiments/test_v020_n9.jl" \
    > "$OUT/benchmark_summary.log" 2>&1

echo "Benchmark complete at $(date -u)"
