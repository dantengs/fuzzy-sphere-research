#!/usr/bin/env bash
#SBATCH --job-name=o5_n10_merge
#SBATCH --partition=node1long
#SBATCH --nodelist=node1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=/scratch/ed/fuzzy_sphere_o5_paper_scale_20260829/logs/o5_n10_merge_%j.out
#SBATCH --error=/scratch/ed/fuzzy_sphere_o5_paper_scale_20260829/logs/o5_n10_merge_%j.err

set -euo pipefail

job_root=${O5_SCALE_ROOT:-/scratch/ed/fuzzy_sphere_o5_paper_scale_20260829}
project_dir=${O5_PROJECT_DIR:-$job_root/dqcp_reproduction}
julia_bin="$job_root/runtime/julia-1.10.12/bin/julia"
result_dir=${O5_RESULT_DIR:-$job_root/results/nm10_block_array}
nm=${O5_NM:-10}
states=${O5_STATES:-14}
eig_tol=${O5_EIG_TOL:-1e-9}
ncv=${O5_NCV:-36}
seed_noise=${O5_SEED_NOISE:-1e-6}
u_values=${O5_U_VALUES:-0.197}
h_values=${O5_H_VALUES:--0.0985}
selection_cost=${O5_SELECTION_COST:-full}
boundary_policy=${O5_BOUNDARY_POLICY:-allow}
cross_n_checkpoint_dir=${O5_CROSS_N_CHECKPOINT_DIR:-$job_root/results/nm8_seed_source_accel/worker_checkpoints}
require_cross_n_seed=${O5_REQUIRE_CROSS_N_SEED:-true}
case "${require_cross_n_seed,,}" in
  true|1|yes) require_cross_n_seed=true ;;
  false|0|no) require_cross_n_seed=false ;;
  *) echo "ERROR: O5_REQUIRE_CROSS_N_SEED must be true or false" >&2; exit 2 ;;
esac
cross_n_args=()
if [[ -d "$cross_n_checkpoint_dir" ]]; then
  cross_n_checkpoint_dir=$(cd "$cross_n_checkpoint_dir" && pwd -P)
  cross_n_args+=(--cross-n-checkpoint-dir="$cross_n_checkpoint_dir")
  cross_n_args+=(--cross-n-relative-sign="${O5_CROSS_N_RELATIVE_SIGN:-1.0}")
elif [[ "$require_cross_n_seed" == true ]]; then
  echo "ERROR: required N=8 canonical seed checkpoint directory is missing: $cross_n_checkpoint_dir" >&2
  echo "Set O5_CROSS_N_CHECKPOINT_DIR to override, or O5_REQUIRE_CROSS_N_SEED=false to allow a random start." >&2
  exit 2
else
  echo "WARNING: N=8 seed directory missing; O5_REQUIRE_CROSS_N_SEED=false permits a random start: $cross_n_checkpoint_dir" >&2
fi

export JULIA_DEPOT_PATH="$job_root/depot"

"$julia_bin" \
  --threads=1 \
  --project="$project_dir" \
  "$project_dir/o5_run/o5_merge_sectors.jl" \
  --sector-mode=highest \
  --selection-cost="$selection_cost" \
  --boundary-policy="$boundary_policy" \
  --nm="$nm" \
  --states="$states" \
  --eig-tol="$eig_tol" \
  --ncv="$ncv" \
  --seed-noise="$seed_noise" \
  "${cross_n_args[@]}" \
  --u-values="$u_values" \
  --h-values="$h_values" \
  --outdir="$result_dir"
