#!/usr/bin/env bash
#SBATCH --job-name=o5_n10_ed
#SBATCH --partition=node1long
#SBATCH --nodelist=node1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=48
#SBATCH --mem=400G
#SBATCH --time=7-00:00:00
#SBATCH --output=/scratch/ed/fuzzy_sphere_o5_paper_scale_20260829/logs/o5_n10_%j.out
#SBATCH --error=/scratch/ed/fuzzy_sphere_o5_paper_scale_20260829/logs/o5_n10_%j.err

set -euo pipefail

job_root=/scratch/ed/fuzzy_sphere_o5_paper_scale_20260829
project_dir=${O5_PROJECT_DIR:-$job_root/dqcp_reproduction}
julia_bin="$job_root/runtime/julia-1.10.12/bin/julia"
result_dir="$job_root/results/nm10"

export JULIA_DEPOT_PATH="$job_root/depot"
export JULIA_NUM_THREADS="$SLURM_CPUS_PER_TASK"
export OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK"

mkdir -p "$result_dir"
cd "$job_root"

echo "job_id=$SLURM_JOB_ID"
echo "node=$(hostname)"
echo "started_utc=$(date -u +%Y-%m-%dT%H:%M:%SZ)"
echo "git_commit=06ecdb1"
echo "julia=$($julia_bin --version)"

"$julia_bin" \
  --threads="$SLURM_CPUS_PER_TASK" \
  --project="$project_dir" \
  "$project_dir/o5_run/o5_vector_scan.jl" \
  --mode=point \
  --sector-mode=highest \
  --nm=10 \
  --states=14 \
  --eig-tol=1e-9 \
  --ncv=36 \
  --num-th="$SLURM_CPUS_PER_TASK" \
  --u-values=0.197 \
  --h-values=-0.0985 \
  --outdir="$result_dir"

echo "finished_utc=$(date -u +%Y-%m-%dT%H:%M:%SZ)"
