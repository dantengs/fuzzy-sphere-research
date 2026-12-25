#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=256G
#SBATCH --exclusive
#SBATCH --hint=nomultithread
#SBATCH --constraint=epyc9755
#SBATCH --time=04:00:00
#SBATCH --job-name=exactL-SO5-N8
set -uo pipefail
DEPLOY=$1
CODE="$DEPLOY/code"
SCRIPT="$CODE/research/so5_exactl_reduction_20260921"
OUT="$DEPLOY/results"
export JULIA_DEPOT_PATH="$DEPLOY/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PROBE_BLAS_THREADS=4
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
mkdir -p "$OUT"
# Both paths run on the same exclusive allocation in separate fresh processes.
# timeout limits each path so a failed reduction cannot prevent the baseline.
srun --cpu-bind=cores python3 "$CODE/cluster/measure.py" --bind-physical --output "$OUT/reduced" --cpus "$SLURM_CPUS_PER_TASK" -- timeout 6600 "$JULIA" --startup-file=no --compiled-modules=no --threads="$SLURM_CPUS_PER_TASK" --gcthreads=1 "$SCRIPT/run_n8.jl" "$OUT/reduced" > "$OUT/reduced.log" 2>&1
NEW_STATUS=$?
srun --cpu-bind=cores python3 "$CODE/cluster/measure.py" --bind-physical --output "$OUT/baseline" --cpus "$SLURM_CPUS_PER_TASK" -- timeout 6600 "$JULIA" --startup-file=no --compiled-modules=no --threads="$SLURM_CPUS_PER_TASK" --gcthreads=1 "$SCRIPT/baseline_n8.jl" "$OUT/baseline" > "$OUT/baseline.log" 2>&1
BASE_STATUS=$?
echo "reduced_exit=$NEW_STATUS baseline_exit=$BASE_STATUS"
if [ "$NEW_STATUS" -eq 0 ] && [ "$BASE_STATUS" -eq 0 ]; then
  "$JULIA" --startup-file=no "$SCRIPT/compare_n8.jl" "$OUT"
else
  exit 1
fi
