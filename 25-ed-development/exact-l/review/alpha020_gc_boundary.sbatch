#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --mem=256G
#SBATCH --exclusive
#SBATCH --hint=nomultithread
#SBATCH --nodelist=example-node-384-2
#SBATCH --time=01:00:00
set -euo pipefail
DEPLOY=$1
OUT=$2
export JULIA_DEPOT_PATH="$DEPLOY/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
for MODE in natural boundary; do
    srun --cpu-bind=cores python3 "$DEPLOY/cluster/measure.py" --bind-physical --output "$OUT/$MODE" --cpus 64 -- /cluster/releases/current/software/julia/1.11.7/bin/julia --startup-file=no --compiled-modules=no --project="$DEPLOY" --threads=64 --gcthreads=1 "$OUT/probe.jl" "$DEPLOY" 9 "$MODE" "$OUT/$MODE"
done
