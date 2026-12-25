#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=256
#SBATCH --hint=nomultithread
#SBATCH --constraint=epyc9755
#SBATCH --exclusive
#SBATCH --mem=0
#SBATCH --time=2-00:00:00
set -euo pipefail
DEPLOY=$1
OUT=$2
SECTOR=$3
mkdir -p "$OUT/telemetry/$SECTOR"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export JULIA_DEPOT_PATH="$DEPLOY/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
scontrol show job "$SLURM_JOB_ID" > "$OUT/telemetry/$SECTOR/job.txt"
srun --cpu-bind=cores python3 "$DEPLOY/cluster/measure.py" --bind-physical --output "$OUT/telemetry/$SECTOR" --cpus 256 -- /cluster/releases/current/software/julia/1.11.7/bin/julia --startup-file=no --compiled-modules=no --project="$DEPLOY" --threads=256 --gcthreads=1 "$DEPLOY/experiments/dqcp_sector_pipeline.jl" 10 "$SECTOR" "$OUT" -0.9437
