#!/usr/bin/env bash
# Shared fail-closed runtime for the approved 2026-09-05 DQCP K batch.
# Sourced by Slurm templates only after the deployment manifest is anchored.

job_root=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830
project_dir="$job_root/project"
analysis_dir="$project_dir/dqcp_analysis"
shared_runtime=/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829
julia_bin="$shared_runtime/runtime/julia-1.10.12/bin/julia"
validator="$analysis_dir/dqcp_kk_validate_20260905.jl"

kk_fail() { echo "ERROR: $*" >&2; return 2; }
kk_hash_file() { sha256sum -- "$1" | awk '{print $1}'; }

kk_check_deployment() {
  : "${DEPLOYMENT_MANIFEST:?Set DEPLOYMENT_MANIFEST}" \
    "${DEPLOYMENT_MANIFEST_SHA256:?Set DEPLOYMENT_MANIFEST_SHA256}"
  [[ "$DEPLOYMENT_MANIFEST_SHA256" =~ ^[0-9a-f]{64}$ ]] || kk_fail "invalid deployment-manifest SHA-256"
  [[ -f "$DEPLOYMENT_MANIFEST" && ! -L "$DEPLOYMENT_MANIFEST" ]] || kk_fail "missing/symlink deployment manifest"
  [[ "$(kk_hash_file "$DEPLOYMENT_MANIFEST")" == "$DEPLOYMENT_MANIFEST_SHA256" ]] || kk_fail "deployment manifest anchor mismatch"
  (cd -- "$project_dir" && sha256sum --strict -c "$DEPLOYMENT_MANIFEST") || kk_fail "deployment files failed hash validation"
}

kk_check_root_name() {
  local root="$1" name="${1##*/}" parent="$job_root/results"
  [[ -d "$parent" && ! -L "$parent" ]] || kk_fail "untrusted results parent"
  [[ "$root" == "$parent/$name" ]] || kk_fail "run root must be one direct child"
  [[ "$name" =~ ^clusterseu_prod_20260905_kk_[A-Za-z0-9._-]+$ ]] || kk_fail "untrusted run-root name"
  [[ ! -e "$root" && ! -L "$root" ]] || kk_fail "run root already exists; never retry into it"
}

kk_science_names() {
  local kind="$1" sector="${2:-0}"
  case "$kind" in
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

kk_manifest_names() {
  kk_science_names "$1" "${2:-0}"
  printf '%s\n' launch.meta exit.meta validation.log sstat_live.log compute_step.id validation_step.id
}

kk_sample_sstat() {
  {
    date -u +sample_utc=%Y-%m-%dT%H:%M:%SZ
    sstat --allsteps --jobs="$SLURM_JOB_ID" --noheader --parsable2 \
      --format=JobID,NTasks,AveCPU,MaxRSS,MaxVMSize,AveRSS || true
  } >> "$RUN_ROOT/sstat_live.log" 2>&1
}

kk_start_monitor() {
  (
    local sleep_pid=''
    trap '[[ -z "$sleep_pid" ]] || kill "$sleep_pid" 2>/dev/null || true; exit 0' TERM
    while :; do
      kk_sample_sstat
      sleep 30 & sleep_pid=$!
      wait "$sleep_pid" || true
    done
  ) &
  monitor_pid=$!
}

kk_stop_monitor() {
  if [[ -n "${monitor_pid:-}" ]]; then
    kill "$monitor_pid" 2>/dev/null || true
    wait "$monitor_pid" 2>/dev/null || true
    monitor_pid=''
    kk_sample_sstat
  fi
}

kk_record_exit() {
  printf 'schema_version=1\nbatch_id=clusterseu_20260905_dqcp_kk_n9_n10_v1\nexit_code=%s\nvalidation_status=%s\nkind=%s\nsector=%s\njob_id=%s\nstarted_utc=%s\nfinished_utc=%s\n' \
    "$1" "$validation_status" "$kind" "$SECTOR" "$SLURM_JOB_ID" \
    "$started_utc" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" > "$RUN_ROOT/exit.meta.tmp"
  mv -T -- "$RUN_ROOT/exit.meta.tmp" "$RUN_ROOT/exit.meta"
}

kk_publish_failure() {
  local rc="$1" exit_sha
  exit_sha="$(kk_hash_file "$RUN_ROOT/exit.meta")" || return 1
  printf 'status=FAILED\nexit_code=%s\nvalidation_status=%s\nexit_meta_sha256=%s\n' \
    "$rc" "$validation_status" "$exit_sha" > "$RUN_ROOT/FAILED.tmp"
  mv -T -- "$RUN_ROOT/FAILED.tmp" "$RUN_ROOT/FAILED"
}

kk_production_exit() {
  local rc=$? manifest_sha file
  trap - EXIT
  set +e
  kk_stop_monitor
  [[ "$rc" != 0 || "$validation_status" == PASS ]] || rc=3
  kk_record_exit "$rc" || rc=4
  if [[ "$rc" == 0 ]]; then
    if ! (cd -- "$RUN_ROOT" && mapfile -t files < <(kk_manifest_names "$kind" "$SECTOR") && \
      sha256sum -- "${files[@]}" > sha256.txt.tmp && mv -T -- sha256.txt.tmp sha256.txt && \
      sha256sum --strict -c sha256.txt); then
      rc=4
      validation_status=HASH_PUBLICATION_FAILED
      kk_record_exit "$rc"
    else
      manifest_sha="$(kk_hash_file "$RUN_ROOT/sha256.txt")"
      if [[ ! "$manifest_sha" =~ ^[0-9a-f]{64}$ ]]; then
        rc=4
        validation_status=HASH_PUBLICATION_FAILED
        kk_record_exit "$rc"
      else
        for file in VALIDATED SUCCESS; do
          printf 'status=PASS\nkind=%s\nsector=%s\nmanifest_sha256=%s\n' \
            "$kind" "$SECTOR" "$manifest_sha" > "$RUN_ROOT/$file.tmp" || { rc=4; break; }
          mv -T -- "$RUN_ROOT/$file.tmp" "$RUN_ROOT/$file" || { rc=4; break; }
        done
        if [[ "$rc" != 0 ]]; then
          validation_status=MARKER_PUBLICATION_FAILED
          kk_record_exit "$rc" || rc=5
        fi
      fi
    fi
  fi
  if [[ "$rc" != 0 ]]; then
    for file in SUCCESS VALIDATED; do
      [[ ! -e "$RUN_ROOT/$file" ]] || mv -T -- "$RUN_ROOT/$file" "$RUN_ROOT/$file.invalid"
    done
    [[ ! -e "$RUN_ROOT/SUCCESS" && ! -e "$RUN_ROOT/VALIDATED" ]] || rc=5
    kk_publish_failure "$rc" || rc=5
  fi
  echo "production_exit=$rc validation_status=$validation_status run_root=$RUN_ROOT"
  exit "$rc"
}

kk_bound_step() {
  local stage="$1"
  shift
  srun --ntasks=1 --cpus-per-task="$SLURM_CPUS_PER_TASK" --cpu-bind=threads --mem-bind=local \
    bash -c 'printf "%s\n" "$SLURM_STEP_ID" > "$1"; shift; echo "step_host=$(hostname) step_id=$SLURM_STEP_ID"; taskset -pc "$$"; grep -E "Cpus_allowed_list|Mems_allowed_list" /proc/self/status; exec "$@"' \
    _ "$RUN_ROOT/${stage}_step.id" "$@"
}

kk_production_main() {
  kind="$1"
  worker="$2"
  shift 2
  : "${RUN_ROOT:?Set a unique RUN_ROOT}" "${SLURM_JOB_ID:?Run under Slurm}"
  SECTOR="${SECTOR:-0}"
  [[ "$SLURM_CPUS_PER_TASK" == 256 ]] || kk_fail "all approved jobs require 256 allocated physical cores"
  [[ "$(hostname -s)" != example-node-384-4 ]] || kk_fail "reserved node is excluded"
  kk_check_deployment
  kk_check_root_name "$RUN_ROOT"
  [[ -x "$julia_bin" ]] || kk_fail "missing Julia runtime"
  [[ -f "$worker" && ! -L "$worker" ]] || kk_fail "missing/symlink worker"
  [[ -f "$validator" && ! -L "$validator" ]] || kk_fail "missing/symlink validator"
  mkdir -- "$RUN_ROOT"
  started_utc="$(date -u +%Y-%m-%dT%H:%M:%SZ)"
  validation_status=NOT_RUN
  monitor_pid=''
  trap kk_production_exit EXIT
  printf 'schema_version=1\nbatch_id=clusterseu_20260905_dqcp_kk_n9_n10_v1\nkind=%s\nsector=%s\nnm=%s\njob_id=%s\nnode=%s\nstarted_utc=%s\nallocated_physical_cores=%s\nfuzzified_threads=48\njulia_threads=1\nblas_threads=1\nworker_sha256=%s\nvalidator_sha256=%s\ndeployment_manifest=%s\ndeployment_manifest_sha256=%s\nproject_sha256=%s\nmanifest_sha256=%s\nscript_sha256=%s\n' \
    "$kind" "$SECTOR" "${NM:?Set NM}" "$SLURM_JOB_ID" "$(hostname -s)" "$started_utc" \
    "$SLURM_CPUS_PER_TASK" "$(kk_hash_file "$worker")" "$(kk_hash_file "$validator")" \
    "$DEPLOYMENT_MANIFEST" "$DEPLOYMENT_MANIFEST_SHA256" \
    "$(kk_hash_file "$project_dir/Project.toml")" "$(kk_hash_file "$project_dir/Manifest.toml")" \
    "$(kk_hash_file "$0")" > "$RUN_ROOT/launch.meta.tmp"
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
  validator_args=("$kind" "$RUN_ROOT")
  [[ "$kind" != zero ]] || validator_args+=("$SECTOR")
  kk_bound_step validation "$julia_bin" --threads=1 --startup-file=no --compiled-modules=no \
    --project="$project_dir" "$validator" "${validator_args[@]}" > "$RUN_ROOT/validation.log" 2>&1
  kk_stop_monitor
  step_id="$(< "$RUN_ROOT/compute_step.id")"
  [[ "$step_id" =~ ^[0-9]+$ ]] || kk_fail "compute step id is not numeric"
  awk -F'|' -v id="$SLURM_JOB_ID.$step_id" '$1==id && $2+0>=1 && $4+0>0 {found=1} END {exit !found}' \
    "$RUN_ROOT/sstat_live.log" || kk_fail "no numeric compute-step RSS evidence"
  validation_status=PASS
}
