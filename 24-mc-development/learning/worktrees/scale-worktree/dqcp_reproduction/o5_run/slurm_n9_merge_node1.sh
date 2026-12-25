#!/usr/bin/env bash
#SBATCH --job-name=o5_n9_merge
#SBATCH --partition=node1long
#SBATCH --nodelist=node1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=/scratch/ed/fuzzy_sphere_o5_paper_scale_20260829/logs/o5_n9_merge_%j.out
#SBATCH --error=/scratch/ed/fuzzy_sphere_o5_paper_scale_20260829/logs/o5_n9_merge_%j.err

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
selection_cost=${O5_SELECTION_COST:-full}
boundary_policy=${O5_BOUNDARY_POLICY:-allow}

[[ -d "$project_dir" ]] || { echo "ERROR: O5 project directory is missing: $project_dir" >&2; exit 2; }
project_dir=$(cd "$project_dir" && pwd -P)

export JULIA_DEPOT_PATH="$job_root/depot"
export JULIA_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1

echo "project_dir=$project_dir result_dir=$result_dir"
echo "N_orb=9 merge; cross-N initialization explicitly disabled"

"$julia_bin" \
  --threads=1 \
  --project="$project_dir" \
  "$project_dir/o5_run/o5_merge_sectors.jl" \
  --sector-mode=highest \
  --selection-cost="$selection_cost" \
  --boundary-policy="$boundary_policy" \
  --nm=9 \
  --states="$states" \
  --eig-tol="$eig_tol" \
  --ncv="$ncv" \
  --seed-noise="$seed_noise" \
  --u-values="$u_values" \
  --h-values="$h_values" \
  --outdir="$result_dir"
