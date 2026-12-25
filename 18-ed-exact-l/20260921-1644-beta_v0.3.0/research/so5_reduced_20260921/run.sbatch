#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --exclusive
#SBATCH --hint=nomultithread
#SBATCH --constraint=epyc7j13
#SBATCH --time=02:00:00
set -euo pipefail
DEPLOY=$1
MODE=$2
export DQCP_CODE="$DEPLOY/code"
export JULIA_DEPOT_PATH="$DEPLOY/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
SCRIPT="$DEPLOY/code/research/so5_reduced_20260921"
OUT="$DEPLOY/results/$MODE"
mkdir -p "$OUT"
if [[ "$MODE" == dimensions ]]; then
    ARGS=("$SCRIPT/dimensions.jl" "$OUT" 8 9 10 11 12)
else
    ARGS=("$SCRIPT/stress_prototype.jl" 6 "$OUT")
fi
srun --cpu-bind=cores python3 "$DEPLOY/code/cluster/measure.py" --bind-physical --output "$OUT" --cpus 16 -- /cluster/releases/current/software/julia/1.11.7/bin/julia --startup-file=no --compiled-modules=no --threads=16 --gcthreads=1 "${ARGS[@]}"
