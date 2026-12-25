#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --hint=nomultithread
#SBATCH --time=02:00:00
set -euo pipefail
BASE=/nfs/work/researcher/alpha_0.1.0_memory
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export JULIA_DEPOT_PATH="$BASE/m08/code/depot"
for VERSION in m02 m08; do
    OUT="$BASE/hotpath_01/$VERSION"
    mkdir -p "$OUT"
    srun --cpu-bind=cores python3 "$BASE/m08/code/cluster/measure.py" --bind-physical --output "$OUT" --cpus 16 -- /cluster/releases/current/software/julia/1.11.7/bin/julia --startup-file=no --compiled-modules=no --project=@stdlib --threads=16 --gcthreads=1 "$BASE/hotpath_01/memory_hotpath_audit.jl" "$BASE/$VERSION/code" "$OUT"
done
