#!/usr/bin/env bash
#SBATCH --job-name=dqcp_ope10_atlas
#SBATCH --partition=node0long
#SBATCH --nodelist=node0
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=160G
#SBATCH --time=2-00:00:00
#SBATCH --array=1-80%2
#SBATCH --output=/nfs/node2/ssd/fuzzy_sphere_so5_dqcp_20260830/logs/dqcp_ope10_atlas_%A_%a.out
#SBATCH --error=/nfs/node2/ssd/fuzzy_sphere_so5_dqcp_20260830/logs/dqcp_ope10_atlas_%A_%a.err

set -euo pipefail
job_root=/nfs/node2/ssd/fuzzy_sphere_so5_dqcp_20260830
project_dir="$job_root/project"
shared_runtime=/nfs/node2/ssd/fuzzy_sphere_o5_paper_scale_20260829
julia_bin="$shared_runtime/runtime/julia-1.10.12/bin/julia"
result_dir="$job_root/results/nm10_ope_block"
edge_dir="$result_dir/atlas_edges"
task=$((SLURM_ARRAY_TASK_ID - 1))
source_sector=$((task % 8 + 1))
angular_l=$((task / 8))

export JULIA_DEPOT_PATH="$shared_runtime/depot"
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK" OMP_DYNAMIC=FALSE OMP_PROC_BIND=close OMP_PLACES=cores
mkdir -p "$edge_dir"
echo "task=$SLURM_ARRAY_TASK_ID source_sector=$source_sector L=$angular_l"

"$julia_bin" --threads=1 --startup-file=no --project="$project_dir" \
  "$project_dir/dqcp_analysis/so5_dqcp_ope_atlas_edges.jl" \
  --nm=10 --source-sector="$source_sector" --L="$angular_l" --M=0 \
  --input-dir="$result_dir" --outdir="$edge_dir" \
  --num-th="$SLURM_CPUS_PER_TASK"
