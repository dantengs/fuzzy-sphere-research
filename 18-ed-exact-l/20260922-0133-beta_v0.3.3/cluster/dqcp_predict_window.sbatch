#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --time=2-00:00:00
set -euo pipefail
DEPLOY=$1
OUT=$2
SECTOR=$3
N=$4
V0=$5
STAGE=${SECTOR}_predicted
mkdir -p "$OUT/telemetry/$STAGE"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export JULIA_DEPOT_PATH="$DEPLOY/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
scontrol show job "$SLURM_JOB_ID" > "$OUT/telemetry/$STAGE/job.txt"
srun --cpu-bind=cores python3 "$DEPLOY/cluster/measure.py" --bind-physical --output "$OUT/telemetry/$STAGE" --cpus "$SLURM_CPUS_PER_TASK" -- /cluster/releases/current/software/julia/1.11.7/bin/julia --startup-file=no --compiled-modules=no --project="$DEPLOY" --threads="$SLURM_CPUS_PER_TASK" --gcthreads=1 "$DEPLOY/experiments/dqcp_predict_window.jl" "$N" "$SECTOR" "$OUT" "$V0" "$DEPLOY/experiments/dqcp_window_history.toml" 0.10
