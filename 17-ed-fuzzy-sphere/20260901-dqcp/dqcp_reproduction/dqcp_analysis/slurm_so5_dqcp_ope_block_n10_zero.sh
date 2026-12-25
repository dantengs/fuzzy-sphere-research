#!/usr/bin/env bash
#SBATCH --job-name=dqcp_ope10_zero
#SBATCH --partition=node0long
#SBATCH --nodelist=node0
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=48
#SBATCH --mem=160G
#SBATCH --time=1-00:00:00
#SBATCH --output=/nfs/node2/ssd/fuzzy_sphere_so5_dqcp_20260830/logs/dqcp_ope10_zero_%j.out
#SBATCH --error=/nfs/node2/ssd/fuzzy_sphere_so5_dqcp_20260830/logs/dqcp_ope10_zero_%j.err

set -euo pipefail
job_root=/nfs/node2/ssd/fuzzy_sphere_so5_dqcp_20260830
project_dir="$job_root/project"
shared_runtime=/nfs/node2/ssd/fuzzy_sphere_o5_paper_scale_20260829
julia_bin="$shared_runtime/runtime/julia-1.10.12/bin/julia"
result_dir="$job_root/results/nm10_ope_block"

export JULIA_DEPOT_PATH="$shared_runtime/depot"
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK" OMP_DYNAMIC=FALSE OMP_PROC_BIND=close OMP_PLACES=cores
mkdir -p "$result_dir"

"$julia_bin" --threads=1 --startup-file=no --project="$project_dir" \
  "$project_dir/dqcp_analysis/so5_dqcp_ope_block.jl" \
  --stage=zero --nm=10 --states=16 --num-th="$SLURM_CPUS_PER_TASK" \
  --eig-tol=1e-8 --ncv=40 --outdir="$result_dir"
