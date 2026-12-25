#!/usr/bin/env bash
set -euo pipefail
umask 077

job_root=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830
project_dir="$job_root/project"
analysis_dir="$project_dir/dqcp_analysis"
plan_base="$job_root/results/dqcp_full_spectrum_kk_plans_20260905_v1"
result_base="$job_root/results/clusterseu_prod_20260905_dqcp_full_spectrum_kk_v1"
deployment_manifest="$analysis_dir/dqcp_full_spectrum_kk_deployment_manifest_20260905_v1.sha256"
julia_bin=/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/runtime/julia-1.10.12/bin/julia

export JULIA_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OMP_NUM_THREADS=48
export OMP_PLACES=cores
export OMP_PROC_BIND=close

require_file() { [[ -f "$1" && ! -L "$1" && -s "$1" ]] || { echo "invalid file: $1" >&2; exit 2; }; }
require_dir() { [[ -d "$1" && ! -L "$1" ]] || { echo "invalid directory: $1" >&2; exit 2; }; }

verify_deployment() {
  require_file "$deployment_manifest"
  (cd "$project_dir" && sha256sum --strict --check "$deployment_manifest")
}

run_full_kk_shard_v1() {
  local nm=$1
  local array_index=${SLURM_ARRAY_TASK_ID:?array task id required}
  local plan_dir="$plan_base/nm$nm"
  local channel_plan="$plan_dir/channel_plan.csv"
  local shard_plan="$plan_dir/shard_plan.csv"
  require_file "$channel_plan"
  require_file "$shard_plan"
  local shard_id
  shard_id=$(awk -F, -v row="$((array_index + 1))" 'NR==row {print $5}' "$shard_plan")
  [[ "$shard_id" =~ ^n[0-9]+_pair_[0-9][0-9]_[0-9][0-9]$ ]] || { echo "bad shard id" >&2; exit 2; }
  local generator_name="DQCP_GENERATOR_DIR_N${nm}"
  local generator_dir=${!generator_name:-}
  require_dir "$generator_dir"
  local e0
  e0=$(awk -F, '$7==0 {print $6; exit}' "$plan_dir/physical_multiplet_membership.csv")
  [[ -n "$e0" ]] || { echo "missing Delta=0 anchor" >&2; exit 2; }
  local cache_name="DQCP_CACHE_INDEX_N${nm}"
  local cache_index=${!cache_name:-none}
  [[ "$cache_index" == none ]] || require_file "$cache_index"
  local run_root="$result_base/nm${nm}/shards/$shard_id"
  [[ ! -e "$run_root" && ! -L "$run_root" ]] || { echo "refuse existing run root: $run_root" >&2; exit 2; }
  mkdir -p -- "$(dirname "$run_root")"
  mkdir -- "$run_root"
  {
    echo "schema_version=dqcp-full-spectrum-kk-launch/v1"
    echo "model_id=so5_dqcp_sp4_half_filled"
    echo "nm=$nm"
    echo "shard_id=$shard_id"
    echo "slurm_job_id=${SLURM_JOB_ID:?}"
    echo "slurm_array_task_id=$array_index"
    echo "host=$(hostname -f)"
    echo "plan_sha256=$(sha256sum -- "$channel_plan" | awk '{print $1}')"
    echo "shard_plan_sha256=$(sha256sum -- "$shard_plan" | awk '{print $1}')"
    echo "deployment_manifest_sha256=$(sha256sum -- "$deployment_manifest" | awk '{print $1}')"
  } > "$run_root/launch.meta"
  FULL_KK_RUN_ROOT=$run_root
  FULL_KK_RC=1
  FULL_KK_VALIDATION_STATUS=NOT_RUN
  trap 'printf "exit_code=%s\nvalidation_status=%s\n" "$FULL_KK_RC" "$FULL_KK_VALIDATION_STATUS" > "$FULL_KK_RUN_ROOT/exit.meta"' EXIT
  srun --cpu-bind=cores "$julia_bin" --threads=1 --startup-file=no --compiled-modules=no --project="$project_dir" \
    "$analysis_dir/dqcp_full_spectrum_kk_shard_20260905_v1.jl" \
    --nm="$nm" --plan="$channel_plan" --shard-plan="$shard_plan" --shard-id="$shard_id" \
    --generator-dir="$generator_dir" --cache-index="$cache_index" --states=72 --num-th=48 \
    --deployment-manifest="$deployment_manifest" --eig-tol=1e-8 --ncv=160 \
    --delta-max=5.5 --e0="$e0" --outdir="$run_root"
  python3 "$analysis_dir/validate_dqcp_full_spectrum_kk_20260905_v1.py" \
    --plan-dir="$plan_dir" --shard-id="$shard_id" --run-dir="$run_root" --publish
  FULL_KK_VALIDATION_STATUS=PASS
  cp -- "$run_root/VALIDATED" "$run_root/SUCCESS"
  FULL_KK_RC=0
}
