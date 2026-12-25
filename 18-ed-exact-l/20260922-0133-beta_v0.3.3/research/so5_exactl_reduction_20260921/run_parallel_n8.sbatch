#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=256G
#SBATCH --exclusive
#SBATCH --hint=nomultithread
#SBATCH --constraint=epyc9755
#SBATCH --time=01:00:00
#SBATCH --job-name=parallel-SO5-N8
set -uo pipefail
DEPLOY=$1
OLD=/nfs/work/researcher/alpha_0.1.0_memory/exactl_so5_n8_20260921_212503
SOURCE=/nfs/work/researcher/alpha_0.1.0_memory/exactl_so5_irreps_n8_20260921_2142/results
SCRIPT="$DEPLOY/code/research/so5_exactl_reduction_20260921"
OUT="$DEPLOY/results"
export JULIA_DEPOT_PATH="$DEPLOY/depot:$OLD/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BASELINE_BLAS_THREADS=4
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
mkdir -p "$OUT"
hostname > "$OUT/node.txt"
srun --cpu-bind=cores python3 "$SCRIPT/measure_multi.py" --bind-physical --output "$OUT/parallel" --cpus 32 -- python3 "$SCRIPT/parallel_saved.py" "$SCRIPT/solve_saved_irrep.jl" "$SOURCE" "$OUT/parallel" "$JULIA" > "$OUT/parallel.log" 2>&1
NEW_STATUS=$?
srun --cpu-bind=cores python3 "$SCRIPT/measure_multi.py" --bind-physical --output "$OUT/baseline" --cpus 32 -- "$JULIA" --startup-file=no --compiled-modules=no --threads=32 --gcthreads=1 "$SCRIPT/baseline_multi_n8.jl" "$OUT/baseline" > "$OUT/baseline.log" 2>&1
BASE_STATUS=$?
echo "parallel_exit=$NEW_STATUS baseline_exit=$BASE_STATUS" | tee "$OUT/exit_status.txt"
test "$NEW_STATUS" -eq 0 && test "$BASE_STATUS" -eq 0
