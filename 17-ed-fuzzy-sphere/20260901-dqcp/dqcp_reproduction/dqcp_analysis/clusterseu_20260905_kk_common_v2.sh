#!/usr/bin/env bash
# Recovery-only runtime.  Reuse the validated v1 publication machinery, then
# tighten identity/provenance for the single N=10 wave-3 v2 rerun.

recovery_common_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)"
source "$recovery_common_dir/clusterseu_20260905_kk_common.sh"

recovery_batch_id=clusterseu_20260905_dqcp_kk_n10_wave3_recovery_v2
recovery_root_name=clusterseu_prod_20260905_kk_n10_cached_projected_ope_v2
validator="$analysis_dir/dqcp_kk_validate_20260905_v2.jl"

kk_check_root_name() {
  local root="$1" parent="$job_root/results"
  [[ -d "$parent" && ! -L "$parent" ]] || kk_fail "untrusted results parent"
  [[ "$root" == "$parent/$recovery_root_name" ]] || kk_fail "recovery run root identity mismatch"
  [[ ! -e "$root" && ! -L "$root" ]] || kk_fail "recovery run root exists; never overwrite/retry into it"
}

kk_science_names() {
  local kind="$1" sector="${2:-0}"
  case "$kind" in
    n10_cached_recovery_v2)
      printf '%s\n' summary.csv k2_spectrum.csv k2_sensitivity.csv generator_coefficients.csv \
        sector_diagnostics.csv projected_ope.csv projection_coefficients.jls cache_index.tsv \
        cache_validation.csv recovery_provenance.csv
      ;;
    n9)
      printf '%s\n' summary.csv k2_spectrum.csv k2_sensitivity.csv generator_coefficients.csv \
        sector_diagnostics.csv projection_coefficients.jls projected_ope.csv
      ;;
    zero)
      printf 'zero_sector_%02d_states.jls\nzero_sector_%02d.csv\n' "$sector" "$sector"
      ;;
    n10_cached)
      printf '%s\n' summary.csv k2_spectrum.csv k2_sensitivity.csv generator_coefficients.csv \
        sector_diagnostics.csv projected_ope.csv projection_coefficients.jls cache_index.tsv cache_validation.csv
      ;;
    *) kk_fail "unknown job kind: $kind" ;;
  esac
}

kk_record_exit() {
  printf 'schema_version=2\nbatch_id=%s\nexit_code=%s\nvalidation_status=%s\nkind=%s\nsector=%s\njob_id=%s\nstarted_utc=%s\nfinished_utc=%s\n' \
    "$recovery_batch_id" "$1" "$validation_status" "$kind" "$SECTOR" "$SLURM_JOB_ID" \
    "$started_utc" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" > "$RUN_ROOT/exit.meta.tmp"
  mv -T -- "$RUN_ROOT/exit.meta.tmp" "$RUN_ROOT/exit.meta"
}

kk_production_main_v2() {
  kind="$1"
  worker="$2"
  shift 2
  : "${RUN_ROOT:?Set the exact recovery RUN_ROOT}" "${SLURM_JOB_ID:?Run under Slurm}"
  SECTOR=0
  [[ "$kind" == n10_cached_recovery_v2 ]] || kk_fail "v2 runtime accepts only the recovery kind"
  [[ "$SLURM_CPUS_PER_TASK" == 256 ]] || kk_fail "recovery requires 256 allocated physical cores"
  [[ "$(hostname -s)" != example-node-384-4 ]] || kk_fail "reserved node is excluded"
  kk_check_deployment
  kk_check_root_name "$RUN_ROOT"
  [[ -x "$julia_bin" ]] || kk_fail "missing Julia runtime"
  [[ -f "$worker" && ! -L "$worker" ]] || kk_fail "missing/symlink recovery worker"
  [[ -f "$validator" && ! -L "$validator" ]] || kk_fail "missing/symlink recovery validator"
  mkdir -- "$RUN_ROOT"
  started_utc="$(date -u +%Y-%m-%dT%H:%M:%SZ)"
  validation_status=NOT_RUN
  monitor_pid=''
  trap kk_production_exit EXIT
  {
    printf 'schema_version=2\n'
    printf 'batch_id=%s\n' "$recovery_batch_id"
    printf 'kind=%s\nsector=0\nnm=%s\n' "$kind" "${NM:?Set NM}"
    printf 'job_id=%s\nnode=%s\nstarted_utc=%s\n' "$SLURM_JOB_ID" "$(hostname -s)" "$started_utc"
    printf 'allocated_physical_cores=%s\nfuzzified_threads=48\njulia_threads=1\nblas_threads=1\n' "$SLURM_CPUS_PER_TASK"
    printf 'worker_sha256=%s\n' "$(kk_hash_file "$worker")"
    printf 'validator_sha256=%s\n' "$(kk_hash_file "$validator")"
    printf 'recovery_contract_sha256=%s\n' "$(kk_hash_file "$analysis_dir/dqcp_kk_recovery_contract_20260905_v2.jl")"
    printf 'recovery_common_sha256=%s\n' "$(kk_hash_file "$analysis_dir/clusterseu_20260905_kk_common_v2.sh")"
    printf 'base_adapter_sha256=%s\n' "$(kk_hash_file "$analysis_dir/dqcp_cached_projected_ope_20260905.jl")"
    printf 'base_validator_sha256=%s\n' "$(kk_hash_file "$analysis_dir/dqcp_kk_validate_20260905.jl")"
    printf 'base_common_sha256=%s\n' "$(kk_hash_file "$analysis_dir/clusterseu_20260905_kk_common.sh")"
    printf 'deployment_manifest=%s\ndeployment_manifest_sha256=%s\n' "$DEPLOYMENT_MANIFEST" "$DEPLOYMENT_MANIFEST_SHA256"
    printf 'cache_config_path=%s\ncache_config_sha256=%s\n' \
      "$CACHE_CONFIG" "$(kk_hash_file "$CACHE_CONFIG")"
    printf 'zero1_manifest_sha256=%s\nzero2_manifest_sha256=%s\nzero13_manifest_sha256=%s\n' \
      "$ZERO1_MANIFEST_SHA256" "$ZERO2_MANIFEST_SHA256" "$ZERO13_MANIFEST_SHA256"
    printf 'project_sha256=%s\n' "$(kk_hash_file "$project_dir/Project.toml")"
    printf 'manifest_sha256=%s\n' "$(kk_hash_file "$project_dir/Manifest.toml")"
    printf 'script_sha256=%s\n' "$(kk_hash_file "$0")"
  } > "$RUN_ROOT/launch.meta.tmp"
  mv -T -- "$RUN_ROOT/launch.meta.tmp" "$RUN_ROOT/launch.meta"

  export JULIA_DEPOT_PATH="$shared_runtime/depot" JULIA_NUM_THREADS=1 JULIA_PKG_PRECOMPILE_AUTO=0
  export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
  export OMP_NUM_THREADS=48 OMP_DYNAMIC=FALSE OMP_PROC_BIND=spread OMP_PLACES=threads OMP_WAIT_POLICY=PASSIVE
  export OMP_DISPLAY_ENV=VERBOSE OMP_DISPLAY_AFFINITY=TRUE
  export OMP_AFFINITY_FORMAT='level=%L thread=%i affinity=%A'
  lscpu
  taskset -pc "$$"
  env | LC_ALL=C sort | grep -E '^(SLURM|OMP|JULIA|OPENBLAS|MKL|BLIS)_'
  : > "$RUN_ROOT/sstat_live.log"
  kk_start_monitor
  validation_status=COMPUTING
  kk_bound_step compute "$@"
  validation_status=VALIDATING
  kk_bound_step validation "$julia_bin" --threads=1 --startup-file=no --compiled-modules=no \
    --project="$project_dir" "$validator" "$kind" "$RUN_ROOT" > "$RUN_ROOT/validation.log" 2>&1
  kk_stop_monitor
  step_id="$(< "$RUN_ROOT/compute_step.id")"
  [[ "$step_id" =~ ^[0-9]+$ ]] || kk_fail "compute step id is not numeric"
  awk -F'|' -v id="$SLURM_JOB_ID.$step_id" '$1==id && $2+0>=1 && $4+0>0 {found=1} END {exit !found}' \
    "$RUN_ROOT/sstat_live.log" || kk_fail "no numeric compute-step RSS evidence"
  validation_status=PASS
}
