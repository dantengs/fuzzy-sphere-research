#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --hint=nomultithread
#SBATCH --threads-per-core=1
set -euo pipefail
DEPLOY=$1
CONFIG=$2
STAGE=$3
ITEM=$4
OUTPUT=$5
CPUS=$6
JULIA_THREADS=$7
BLAS_THREADS=$8
JULIA=$9
DEPOT=${10}
KEY=$STAGE
if [[ -n "$ITEM" ]]; then KEY="${STAGE}_${ITEM}"; fi
METRICS="$OUTPUT/telemetry/$KEY/job-${SLURM_JOB_ID:-local}"
mkdir -p "$METRICS"
export JULIA_DEPOT_PATH="$DEPOT"
export JULIA_PKG_PRECOMPILE_AUTO=0
export OPENBLAS_NUM_THREADS="$BLAS_THREADS" MKL_NUM_THREADS="$BLAS_THREADS" OMP_NUM_THREADS="$BLAS_THREADS"
export JULIA_EXCLUSIVE=0
export RAW_STAGE_CPU_BUDGET="$CPUS" RAW_STAGE_JULIA_THREADS="$JULIA_THREADS"
export RAW_STAGE_BLAS_THREADS="$BLAS_THREADS" RAW_STAGE_WORKERS=1 RAW_STAGE_PREFETCH=0
ARGS=("$CONFIG" "$STAGE")
if [[ -n "$ITEM" ]]; then ARGS+=("$ITEM"); fi
srun --cpu-bind=cores --cpus-per-task="$CPUS" python3 "$DEPLOY/cluster/measure.py" --bind-physical --output "$METRICS" --cpus "$CPUS" -- "$JULIA" --startup-file=no --compiled-modules=no --threads="$JULIA_THREADS" --gcthreads=1 --project="$DEPLOY" "$DEPLOY/experiments/raw_pipeline.jl" "${ARGS[@]}"
