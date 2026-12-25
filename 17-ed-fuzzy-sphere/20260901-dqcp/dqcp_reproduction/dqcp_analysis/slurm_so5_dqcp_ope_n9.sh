#!/usr/bin/env bash
#SBATCH --job-name=dqcp_ope_n9
#SBATCH --partition=node0long
#SBATCH --nodelist=node0
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=48
#SBATCH --mem=384G
#SBATCH --time=2-00:00:00
#SBATCH --output=/nfs/node2/ssd/fuzzy_sphere_so5_dqcp_20260830/logs/dqcp_ope_n9_%j.out
#SBATCH --error=/nfs/node2/ssd/fuzzy_sphere_so5_dqcp_20260830/logs/dqcp_ope_n9_%j.err

set -euo pipefail

job_root=/nfs/node2/ssd/fuzzy_sphere_so5_dqcp_20260830
project_dir="$job_root/project"
shared_runtime=/nfs/node2/ssd/fuzzy_sphere_o5_paper_scale_20260829
julia_bin="$shared_runtime/runtime/julia-1.10.12/bin/julia"
result_dir="$job_root/results/nm9"

[[ -x "$julia_bin" ]] || { echo "ERROR: Julia runtime missing: $julia_bin" >&2; exit 2; }
[[ -f "$project_dir/Project.toml" ]] || { echo "ERROR: project missing: $project_dir" >&2; exit 2; }
[[ -f "$project_dir/dqcp_analysis/so5_dqcp_ope.jl" ]] || { echo "ERROR: DQCP script missing" >&2; exit 2; }

export JULIA_DEPOT_PATH="$shared_runtime/depot"
export JULIA_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK"
export OMP_DYNAMIC=FALSE
export OMP_PROC_BIND=close
export OMP_PLACES=cores
export OMP_WAIT_POLICY=PASSIVE

mkdir -p "$result_dir"

echo "job_id=$SLURM_JOB_ID"
echo "node=$(hostname)"
echo "started_utc=$(date -u +%Y-%m-%dT%H:%M:%SZ)"
echo "julia=$($julia_bin --version)"
echo "script_sha256=$(sha256sum "$project_dir/dqcp_analysis/so5_dqcp_ope.jl" | awk '{print $1}')"
echo "N_orb=9 V/U=0.9150 states=12 FuzzifiED_threads=$SLURM_CPUS_PER_TASK"

"$julia_bin" \
  --threads=1 \
  --startup-file=no \
  --project="$project_dir" \
  "$project_dir/dqcp_analysis/so5_dqcp_ope.jl" \
  --nm=9 \
  --states=12 \
  --num-th="$SLURM_CPUS_PER_TASK" \
  --out="$result_dir/so5_dqcp_ope_nm9.csv"

echo "finished_utc=$(date -u +%Y-%m-%dT%H:%M:%SZ)"
