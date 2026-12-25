#!/usr/bin/env bash
#SBATCH --job-name=dqcp_ope_n10
#SBATCH --partition=node0long
#SBATCH --nodelist=node0
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --mem=470G
#SBATCH --time=7-00:00:00
#SBATCH --output=/nfs/node2/ssd/fuzzy_sphere_so5_dqcp_20260830/logs/dqcp_ope_n10_%j.out
#SBATCH --error=/nfs/node2/ssd/fuzzy_sphere_so5_dqcp_20260830/logs/dqcp_ope_n10_%j.err

set -euo pipefail

job_root=/nfs/node2/ssd/fuzzy_sphere_so5_dqcp_20260830
project_dir="$job_root/project"
shared_runtime=/nfs/node2/ssd/fuzzy_sphere_o5_paper_scale_20260829
julia_bin="$shared_runtime/runtime/julia-1.10.12/bin/julia"
result_dir="$job_root/results/nm10_ope"

export JULIA_DEPOT_PATH="$shared_runtime/depot"
export JULIA_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK"
export OMP_DYNAMIC=FALSE
export OMP_PROC_BIND=close
export OMP_PLACES=cores
export OMP_WAIT_POLICY=PASSIVE

mkdir -p "$result_dir"
echo "job_id=$SLURM_JOB_ID node=$(hostname) started_utc=$(date -u +%Y-%m-%dT%H:%M:%SZ)"
echo "N_orb=10 V/U=0.9437 states=8 threads=$SLURM_CPUS_PER_TASK"
echo "script_sha256=$(sha256sum "$project_dir/dqcp_analysis/so5_dqcp_ope.jl" | awk '{print $1}')"

"$julia_bin" \
  --threads=1 \
  --startup-file=no \
  --project="$project_dir" \
  "$project_dir/dqcp_analysis/so5_dqcp_ope.jl" \
  --nm=10 \
  --states=8 \
  --num-th="$SLURM_CPUS_PER_TASK" \
  --out="$result_dir/so5_dqcp_ope_nm10.csv"

echo "finished_utc=$(date -u +%Y-%m-%dT%H:%M:%SZ)"
