#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --exclusive
#SBATCH --hint=nomultithread
#SBATCH --constraint=epyc7j13
#SBATCH --time=04:00:00
set -euo pipefail
DEPLOY=$1
N=$2
V0=$3
OUT="$DEPLOY/results/N$N"
CODE="$DEPLOY/code"
SCRIPT="$CODE/research/so5_standalone_20260921"
export JULIA_DEPOT_PATH="$DEPLOY/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PROBE_BLAS_THREADS=4
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
mkdir -p "$OUT"
srun --cpu-bind=cores python3 "$CODE/cluster/measure.py" --bind-physical --output "$OUT/new" --cpus "$SLURM_CPUS_PER_TASK" -- "$JULIA" --startup-file=no --compiled-modules=no --threads="$SLURM_CPUS_PER_TASK" --gcthreads=1 "$SCRIPT/standalone.jl" "$N" "$OUT/new" "$V0"
srun --cpu-bind=cores python3 "$CODE/cluster/measure.py" --bind-physical --output "$OUT/baseline" --cpus "$SLURM_CPUS_PER_TASK" -- "$JULIA" --startup-file=no --compiled-modules=no --threads="$SLURM_CPUS_PER_TASK" --gcthreads=1 "$SCRIPT/baseline.jl" "$N" "$OUT/baseline" "$V0"
"$JULIA" --startup-file=no "$SCRIPT/compare.jl" "$OUT" "$N"
