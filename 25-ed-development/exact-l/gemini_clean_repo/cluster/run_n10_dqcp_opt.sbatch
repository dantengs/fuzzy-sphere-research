#!/bin/bash
#SBATCH --job-name=dqcp_n10_opt
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=128
#SBATCH --time=04:00:00
#SBATCH --partition=normal
#SBATCH --nodelist=example-node-384-1
#SBATCH --hint=nomultithread
#SBATCH --output=/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/results/gemini_n10_dqcp_opt_20260917/slurm-%j.out
#SBATCH --error=/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/results/gemini_n10_dqcp_opt_20260917/slurm-%j.err

set -e
ROOT=/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/deployments/gemini_n2b
OUTDIR=/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/results/gemini_n10_dqcp_opt_20260917
mkdir -p "$OUTDIR"

export JULIA_DEPOT_PATH="$ROOT/depot"
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OMP_NUM_THREADS=1
export JULIA_NUM_THREADS=128

JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia

python3 "$ROOT/cluster/measure.py" --bind-physical --output "$OUTDIR" --cpus 128 -- \
    $JULIA --startup-file=no --threads=128 --gcthreads=1 \
    --project="$ROOT" "$ROOT/experiments/n8_pipeline.jl" \
    dqcp 10 "$OUTDIR" compressed dense stream complete \
    > "$OUTDIR/process.log" 2>&1
