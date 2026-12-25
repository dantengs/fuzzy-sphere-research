#!/usr/bin/env bash
set -euo pipefail
source /nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/project/dqcp_analysis/clusterseu_20260905_dqcp_full_kk_common_v2.sh

cache_result_base="$job_root/results/clusterseu_prod_20260905_dqcp_full_spectrum_cache_v4"
deployment_manifest="$analysis_dir/dqcp_full_spectrum_cache_deployment_manifest_20260905_v4.sha256"

run_full_cache_shard_v4() {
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
  local run_root="$cache_result_base/nm${nm}/shards/$shard_id"
  [[ ! -e "$run_root" && ! -L "$run_root" ]] || { echo "refuse existing run root: $run_root" >&2; exit 2; }
  mkdir -p -- "$(dirname "$run_root")"
  mkdir -- "$run_root"
  {
    echo "schema_version=dqcp-full-spectrum-cache-launch/v4"
    echo "model_id=so5_dqcp_sp4_half_filled"
    echo "nm=$nm"
    echo "shard_id=$shard_id"
    echo "job_id=${SLURM_JOB_ID:?}"
    echo "array_index=$array_index"
    echo "host=$(hostname -f)"
    echo "plan_sha256=$(sha256sum -- "$channel_plan" | awk '{print $1}')"
    echo "shard_plan_sha256=$(sha256sum -- "$shard_plan" | awk '{print $1}')"
    echo "deployment_manifest_sha256=$(sha256sum -- "$deployment_manifest" | awk '{print $1}')"
  } > "$run_root/launch.meta"
  CACHE_RUN_ROOT=$run_root
  CACHE_RC=1
  CACHE_VALIDATION_STATUS=NOT_RUN
  trap 'printf "exit_code=%s\nvalidation_status=%s\n" "$CACHE_RC" "$CACHE_VALIDATION_STATUS" > "$CACHE_RUN_ROOT/exit.meta"' EXIT
  srun --cpu-bind=cores "$julia_bin" --threads=1 --startup-file=no --compiled-modules=no --project="$project_dir" \
    "$analysis_dir/dqcp_full_spectrum_kk_shard_20260905_v1.jl" \
    --nm="$nm" --plan="$channel_plan" --shard-plan="$shard_plan" --shard-id="$shard_id" \
    --generator-dir="$generator_dir" --cache-index="$cache_index" --states=72 --num-th=48 \
    --deployment-manifest="$deployment_manifest" --eig-tol=1e-8 --ncv=160 \
    --delta-max=5.5 --e0="$e0" --stage=cache-only --outdir="$run_root"
  python3 "$analysis_dir/validate_dqcp_full_spectrum_cache_shard_20260905_v4.py" \
    --run-dir="$run_root" --nm="$nm" --shard-id="$shard_id"
  CACHE_VALIDATION_STATUS=PYTHON_PREFLIGHT_PASS
  srun --cpu-bind=cores "$julia_bin" --threads=1 --startup-file=no --compiled-modules=no --project="$project_dir" \
    "$analysis_dir/validate_dqcp_full_spectrum_cache_shard_20260905_v4.jl" \
    --run-dir="$run_root" --nm="$nm" --shard-id="$shard_id" \
    --deployment-manifest="$deployment_manifest" --publish
  CACHE_VALIDATION_STATUS=INDEPENDENT_JULIA_PASS
  CACHE_RC=0
}
