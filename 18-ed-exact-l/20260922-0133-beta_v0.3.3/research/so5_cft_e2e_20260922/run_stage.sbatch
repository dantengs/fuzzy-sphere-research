#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --time=2-00:00:00
set -euo pipefail
DEPLOY=$1
TARGETS=$2
OUT=$3
STAGE=$4
N=$5
V0=$6
HISTORY=$7
mkdir -p "$OUT/telemetry/$STAGE"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export TARGET_SOLVE_BLAS_THREADS=${TARGET_SOLVE_BLAS_THREADS:-8}
ARPACK_RUNTIME_ROOT=${ARPACK_RUNTIME_ROOT:-/nfs/work/researcher/alpha_0.1.0_memory/arpack_solver_20260922}
test -d "$ARPACK_RUNTIME_ROOT/vendor"
test -d "$ARPACK_RUNTIME_ROOT/depot"
export JULIA_LOAD_PATH="$ARPACK_RUNTIME_ROOT/vendor:@:@stdlib"
export JULIA_DEPOT_PATH="$ARPACK_RUNTIME_ROOT/depot:/home/researcher/.julia"
scontrol show job "$SLURM_JOB_ID" > "$OUT/telemetry/$STAGE/job.txt"
srun --cpu-bind=cores python3 "$DEPLOY/cluster/measure.py" --bind-physical --output "$OUT/telemetry/$STAGE" --cpus "$SLURM_CPUS_PER_TASK" -- /cluster/releases/current/software/julia/1.11.7/bin/julia --startup-file=no --compiled-modules=no --project="$DEPLOY" --threads="$SLURM_CPUS_PER_TASK" --gcthreads=1 "$DEPLOY/research/so5_cft_e2e_20260922/pipeline.jl" "$TARGETS" "$OUT" "$N" "$STAGE" "$V0" "$HISTORY"
