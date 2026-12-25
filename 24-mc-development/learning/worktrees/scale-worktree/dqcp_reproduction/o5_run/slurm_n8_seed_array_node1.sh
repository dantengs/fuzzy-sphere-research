#!/usr/bin/env bash
#SBATCH --job-name=o5_n8_seed
#SBATCH --partition=node1long
#SBATCH --nodelist=node1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=80G
#SBATCH --time=1-00:00:00
#SBATCH --array=1-5%1
#SBATCH --output=/scratch/ed/fuzzy_sphere_o5_paper_scale_20260829/logs/o5_n8_seed_%A_%a.out
#SBATCH --error=/scratch/ed/fuzzy_sphere_o5_paper_scale_20260829/logs/o5_n8_seed_%A_%a.err

set -euo pipefail

job_root=${O5_SCALE_ROOT:-/scratch/ed/fuzzy_sphere_o5_paper_scale_20260829}
project_dir=${O5_PROJECT_DIR:-$job_root/dqcp_reproduction}
julia_bin="$job_root/runtime/julia-1.10.12/bin/julia"
result_dir=${O5_N8_SEED_RESULT_DIR:-$job_root/results/nm8_seed_source_accel}
seed_noise=${O5_SEED_NOISE:-1e-6}

export JULIA_DEPOT_PATH="$job_root/depot"
export JULIA_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK"
export OMP_DYNAMIC=FALSE
export OMP_PROC_BIND=close
export OMP_PLACES=cores
export OMP_WAIT_POLICY=PASSIVE

mkdir -p "$result_dir"
cd "$job_root"

echo "job_id=$SLURM_JOB_ID array_job_id=$SLURM_ARRAY_JOB_ID block_index=$SLURM_ARRAY_TASK_ID"
echo "node=$(hostname) started_utc=$(date -u +%Y-%m-%dT%H:%M:%SZ)"
echo "N_orb=8 canonical seed source; cross-N initialization disabled"

"$julia_bin" \
  --threads=1 \
  --project="$project_dir" \
  "$project_dir/o5_run/o5_block_task.jl" \
  --sector-mode=highest \
  --block-index="$SLURM_ARRAY_TASK_ID" \
  --nm=8 \
  --states=14 \
  --eig-tol=1e-9 \
  --ncv=36 \
  --num-th="$SLURM_CPUS_PER_TASK" \
  --u-values=0.197 \
  --h-values=-0.0985 \
  --save-ground=true \
  --seed-noise="$seed_noise" \
  --outdir="$result_dir"

echo "finished_utc=$(date -u +%Y-%m-%dT%H:%M:%SZ)"
echo "canonical_seed_root=$result_dir/worker_checkpoints"
