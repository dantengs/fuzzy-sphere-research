#!/usr/bin/env bash
#SBATCH --job-name=o5_n9_blk
#SBATCH --partition=node1long
#SBATCH --nodelist=node1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=24
#SBATCH --mem=96G
#SBATCH --time=3-00:00:00
#SBATCH --array=1-5%1
#SBATCH --output=/scratch/ed/fuzzy_sphere_o5_paper_scale_20260829/logs/o5_n9_block_%A_%a.out
#SBATCH --error=/scratch/ed/fuzzy_sphere_o5_paper_scale_20260829/logs/o5_n9_block_%A_%a.err

set -euo pipefail

job_root=${O5_SCALE_ROOT:-/scratch/ed/fuzzy_sphere_o5_paper_scale_20260829}
project_dir=${O5_PROJECT_DIR:-$job_root/dqcp_reproduction}
julia_bin="$job_root/runtime/julia-1.10.12/bin/julia"
result_dir=${O5_N9_RESULT_DIR:-$job_root/results/nm9_block_array}
states=${O5_STATES:-14}
eig_tol=${O5_EIG_TOL:-1e-9}
ncv=${O5_NCV:-36}
seed_noise=${O5_SEED_NOISE:-1e-6}
u_values=${O5_U_VALUES:-0.197}
h_values=${O5_H_VALUES:--0.0985}

[[ -d "$project_dir" ]] || { echo "ERROR: O5 project directory is missing: $project_dir" >&2; exit 2; }
project_dir=$(cd "$project_dir" && pwd -P)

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
echo "project_dir=$project_dir result_dir=$result_dir"
echo "N_orb=9; cross-N initialization explicitly disabled (N=7 mapping is unsafe)"

"$julia_bin" \
  --threads=1 \
  --project="$project_dir" \
  "$project_dir/o5_run/o5_block_task.jl" \
  --sector-mode=highest \
  --block-index="$SLURM_ARRAY_TASK_ID" \
  --nm=9 \
  --states="$states" \
  --eig-tol="$eig_tol" \
  --ncv="$ncv" \
  --num-th="$SLURM_CPUS_PER_TASK" \
  --u-values="$u_values" \
  --h-values="$h_values" \
  --save-ground=true \
  --seed-noise="$seed_noise" \
  --outdir="$result_dir"

echo "finished_utc=$(date -u +%Y-%m-%dT%H:%M:%SZ)"
