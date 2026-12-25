#!/bin/bash
#SBATCH --job-name=dqcp_n11_96c
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=96
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --mem=0
#SBATCH --time=24:00:00
#SBATCH --partition=normal
#SBATCH --nodelist=example-node-512-1
#SBATCH --output=/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/results/dqcp_n11_scale_test_96c/slurm-%j.out
#SBATCH --error=/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/results/dqcp_n11_scale_test_96c/slurm-%j.err

set -e
DEPLOY="/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/deployments/gemini_n2b"
OUT="/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/results/dqcp_n11_scale_test_96c"
mkdir -p "$OUT"

export JULIA_DEPOT_PATH="$DEPLOY/depot"
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OMP_NUM_THREADS=1
export JULIA_NUM_THREADS=96

JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
MEASURE="$DEPLOY/tools/measure.py"

python3 "$MEASURE" node --out "$OUT/node.txt"
python3 "$MEASURE" process --out "$OUT/samples.csv" --json-out "$OUT/resources.json" \
  --cpus 96 --bind-physical \
  -- "$JULIA" --project="$DEPLOY" --threads=96 "$DEPLOY/experiments/run_dqcp_sector.jl" 11 0 0 0 1.0 -0.7 "$OUT" 6
