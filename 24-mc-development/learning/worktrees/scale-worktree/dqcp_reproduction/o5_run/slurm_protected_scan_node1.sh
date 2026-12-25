#!/usr/bin/env bash
#SBATCH --job-name=o5_prot_scan
#SBATCH --partition=node1long
#SBATCH --nodelist=node1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=24
#SBATCH --mem=48G
#SBATCH --time=1-00:00:00
#SBATCH --array=4-7%1
#SBATCH --output=/scratch/ed/fuzzy_sphere_o5_paper_scale_20260829/logs/o5_protected_%A_%a.out
#SBATCH --error=/scratch/ed/fuzzy_sphere_o5_paper_scale_20260829/logs/o5_protected_%A_%a.err

set -euo pipefail

job_root=${O5_SCALE_ROOT:-/scratch/ed/fuzzy_sphere_o5_paper_scale_20260829}
project_dir=${O5_PROJECT_DIR:-$job_root/dqcp_reproduction}
julia_bin="$job_root/runtime/julia-1.10.12/bin/julia"
scan_label=${O5_SCAN_LABEL:-protected_coarse_edge}
nm=${O5_NM:-$SLURM_ARRAY_TASK_ID}
states=${O5_STATES:-14}
eig_tol=${O5_EIG_TOL:-1e-9}
ncv=${O5_NCV:-36}
u_values=${O5_U_VALUES:-0.177,0.182,0.187}
h_values=${O5_H_VALUES:--0.096,-0.0935,-0.091}
selection_cost=${O5_SELECTION_COST:-protected}
boundary_policy=${O5_BOUNDARY_POLICY:-warn}
seed_noise=${O5_SEED_NOISE:-1e-6}
result_dir=${O5_RESULT_DIR:-$job_root/results/protected_tuning_20260830/$scan_label/nm$nm}
checkpoint_dir=${O5_CHECKPOINT_DIR:-$result_dir/checkpoints}

[[ -d "$project_dir" ]] || {
  echo "ERROR: O5 project directory is missing: $project_dir" >&2
  exit 2
}
project_dir=$(cd "$project_dir" && pwd -P)

export JULIA_DEPOT_PATH="$job_root/depot"
export JULIA_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK"
export OMP_DYNAMIC=FALSE
export OMP_PROC_BIND=close
export OMP_PLACES=cores
export OMP_WAIT_POLICY=PASSIVE

mkdir -p "$result_dir" "$checkpoint_dir"
cd "$job_root"

echo "job_id=$SLURM_JOB_ID array_task=$SLURM_ARRAY_TASK_ID node=$(hostname)"
echo "started_utc=$(date -u +%Y-%m-%dT%H:%M:%SZ)"
echo "project_dir=$project_dir"
echo "result_dir=$result_dir checkpoint_dir=$checkpoint_dir"
echo "N_orb=$nm selection_cost=$selection_cost boundary_policy=$boundary_policy"
echo "U1=$u_values"
echo "h1=$h_values"

"$julia_bin" \
  --threads=1 \
  --project="$project_dir" \
  "$project_dir/o5_run/o5_vector_scan.jl" \
  --mode=scan \
  --sector-mode=highest \
  --selection-cost="$selection_cost" \
  --boundary-policy="$boundary_policy" \
  --nm="$nm" \
  --states="$states" \
  --eig-tol="$eig_tol" \
  --ncv="$ncv" \
  --num-th="$SLURM_CPUS_PER_TASK" \
  --u-values="$u_values" \
  --h-values="$h_values" \
  --checkpoint-dir="$checkpoint_dir" \
  --resume=true \
  --save-seed=ground \
  --seed-noise="$seed_noise" \
  --outdir="$result_dir"

echo "finished_utc=$(date -u +%Y-%m-%dT%H:%M:%SZ)"
