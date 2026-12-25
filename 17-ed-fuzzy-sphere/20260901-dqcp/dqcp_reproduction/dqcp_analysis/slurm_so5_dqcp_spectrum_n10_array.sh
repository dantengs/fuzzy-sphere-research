#!/usr/bin/env bash
#SBATCH --job-name=dqcp_spec_n10
#SBATCH --partition=node1long
#SBATCH --nodelist=node1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=48
#SBATCH --mem=400G
#SBATCH --time=3-00:00:00
#SBATCH --array=1-20%1
#SBATCH --output=/nfs/node2/ssd/fuzzy_sphere_so5_dqcp_20260830/logs/dqcp_spec_n10_%A_%a.out
#SBATCH --error=/nfs/node2/ssd/fuzzy_sphere_so5_dqcp_20260830/logs/dqcp_spec_n10_%A_%a.err

set -euo pipefail

job_root=/nfs/node2/ssd/fuzzy_sphere_so5_dqcp_20260830
project_dir="$job_root/project"
shared_runtime=/nfs/node2/ssd/fuzzy_sphere_o5_paper_scale_20260829
julia_bin="$shared_runtime/runtime/julia-1.10.12/bin/julia"
result_dir="$job_root/results/nm10_spectrum/sectors"

export JULIA_DEPOT_PATH="$shared_runtime/depot"
export JULIA_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK"
export OMP_DYNAMIC=FALSE
export OMP_PROC_BIND=close
export OMP_PLACES=cores
export OMP_WAIT_POLICY=PASSIVE

mkdir -p "$result_dir"
echo "job_id=$SLURM_JOB_ID array_job=$SLURM_ARRAY_JOB_ID sector=$SLURM_ARRAY_TASK_ID"
echo "node=$(hostname) started_utc=$(date -u +%Y-%m-%dT%H:%M:%SZ)"
echo "N_orb=10 V/U=0.9437 states_per_sector=50 threads=$SLURM_CPUS_PER_TASK"

"$julia_bin" \
  --threads=1 \
  --startup-file=no \
  --project="$project_dir" \
  "$project_dir/dqcp_analysis/so5_dqcp_sector_task.jl" \
  --nm=10 \
  --states=50 \
  --v0=-0.9437 \
  --sector-index="$SLURM_ARRAY_TASK_ID" \
  --num-th="$SLURM_CPUS_PER_TASK" \
  --eig-tol=1e-8 \
  --ncv=110 \
  --outdir="$result_dir"

echo "finished_utc=$(date -u +%Y-%m-%dT%H:%M:%SZ)"
