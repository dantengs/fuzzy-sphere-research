#!/usr/bin/env bash
# Sourced only after the caller verifies this file's SHA-256.
job_root=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830
project_dir="$job_root/project"
analysis_dir="$project_dir/dqcp_analysis"
shared_runtime=/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829
julia_bin="$shared_runtime/runtime/julia-1.10.12/bin/julia"
validator="$analysis_dir/clusterseu_20260904_validate.jl"
validator_sha=3fd8f8258746a004851dc6a5fa68d164771076cafe0d98238d21be77310dc7a3
spectrum_sha=36ac1f7b0a001aff42a9964c101ba20242d52195640b233d26d6d9c3fb41e637
ope_sha=3102d5d3d579637c25696a794f733d17758cbf17f39785466fbb57665a6a8e0e
ope_include_sha=d8c84d0b9d5523ef0edcbd2ba526275a6858d93ea29fbb96c380dc0d3f691a9f

fail() { echo "ERROR: $*" >&2; return 2; }
hash_file() { sha256sum -- "$1" | awk '{print $1}'; }
check_hash() {
  [[ -f "$1" && ! -L "$1" ]] && [[ "$(hash_file "$1")" == "$2" ]] || fail "hash/file mismatch: $1"
}
meta_value() {
  awk -v key="$2" 'index($0,key "=")==1 {count++; value=substr($0,length(key)+2)} END {if(count!=1) exit 1; print value}' "$1"
}
check_root_name() {
  local root="$1" name="${1##*/}" parent="$job_root/results"
  [[ -d "$parent" && ! -L "$parent" && "$root" == "$parent/$name" && "$name" =~ ^clusterseu_prod_[A-Za-z0-9._-]+$ && ! -L "$root" ]] || fail "untrusted run root: $root"
}
output_names() {
  if [[ "$1" == spectrum ]]; then printf 'sector_%02d.csv\n' "$2"; else
    printf 'weight11_sector_%s_states.jls\nweight11_sector_%s.jls\nweight11_sector_%s.csv\n' "$2" "$2" "$2"
  fi
}
manifest_names() {
  output_names "$1" "$2"
  printf '%s\n' launch.meta exit.meta validation.log sstat_live.log compute_step.id validation_step.id
}
check_passed_root() {
  local root="$1" expected_kind="$2" expected_sector="$3" file expected_worker
  check_root_name "$root"
  [[ -d "$root" ]] || fail "predecessor root absent: $root"
  for file in VALIDATED SUCCESS sha256.txt launch.meta exit.meta; do
    [[ -s "$root/$file" && ! -L "$root/$file" ]] || fail "missing gate artifact: $root/$file"
  done
  [[ "$(meta_value "$root/launch.meta" kind)" == "$expected_kind" && "$(meta_value "$root/launch.meta" sector)" == "$expected_sector" ]] || fail "predecessor kind/sector mismatch"
  [[ "$(meta_value "$root/exit.meta" exit_code)" == 0 && "$(meta_value "$root/exit.meta" validation_status)" == PASS ]] || fail "predecessor did not exit validated"
  [[ "$(meta_value "$root/exit.meta" kind)" == "$expected_kind" && "$(meta_value "$root/exit.meta" sector)" == "$expected_sector" ]] || fail "predecessor exit identity mismatch"
  expected_worker="$spectrum_sha"; [[ "$expected_kind" != ope ]] || expected_worker="$ope_sha"
  [[ "$(meta_value "$root/launch.meta" worker_sha256)" == "$expected_worker" && "$(meta_value "$root/launch.meta" helper_sha256)" == "$expected_helper_sha" && "$(meta_value "$root/launch.meta" validator_sha256)" == "$validator_sha" ]] || fail "predecessor dependency pin mismatch"
  cmp -s "$root/VALIDATED" "$root/SUCCESS" || fail "completion markers disagree"
  [[ "$(meta_value "$root/SUCCESS" kind)" == "$expected_kind" && "$(meta_value "$root/SUCCESS" sector)" == "$expected_sector" && "$(meta_value "$root/SUCCESS" manifest_sha256)" == "$(hash_file "$root/sha256.txt")" ]] || fail "completion marker mismatch"
  awk 'NF!=2 || length($1)!=64 || $1~/[^0-9a-f]/ || $2~/\// {exit 1}' "$root/sha256.txt" || fail "unsafe manifest format"
  diff -u <(manifest_names "$expected_kind" "$expected_sector" | LC_ALL=C sort) <(awk '{print $2}' "$root/sha256.txt" | LC_ALL=C sort) || fail "manifest file set mismatch"
  while IFS= read -r file; do [[ -f "$root/$file" && ! -L "$root/$file" ]] || fail "missing/symlink gate file: $file"; done < <(manifest_names "$expected_kind" "$expected_sector")
  (cd -- "$root" && sha256sum --strict -c sha256.txt)
}
sample_sstat() {
  { date -u +sample_utc=%Y-%m-%dT%H:%M:%SZ
    sstat --allsteps --jobs="$SLURM_JOB_ID" --noheader --parsable2 --format=JobID,NTasks,AveCPU,MaxRSS,MaxVMSize,AveRSS || true
  } >> "$RUN_ROOT/sstat_live.log" 2>&1
}
start_monitor() {
  ( local sleep_pid=''; trap '[[ -z "$sleep_pid" ]] || kill "$sleep_pid" 2>/dev/null || true; exit 0' TERM
    while :; do sample_sstat; sleep 30 & sleep_pid=$!; wait "$sleep_pid" || true; done
  ) &
  monitor_pid=$!
}
stop_monitor() {
  if [[ -n "${monitor_pid:-}" ]]; then
    kill "$monitor_pid" 2>/dev/null || true
    wait "$monitor_pid" 2>/dev/null || true
    monitor_pid=''
    sample_sstat
  fi
}
record_exit() {
  printf 'exit_code=%s\nvalidation_status=%s\nkind=%s\nsector=%s\njob_id=%s\nstarted_utc=%s\nfinished_utc=%s\n' \
    "$1" "$validation_status" "$kind" "$SECTOR" "$SLURM_JOB_ID" "$started_utc" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" > "$RUN_ROOT/exit.meta.tmp"
  mv -T -- "$RUN_ROOT/exit.meta.tmp" "$RUN_ROOT/exit.meta"
}
production_exit() {
  local rc=$? manifest_sha file
  trap - EXIT
  set +e
  stop_monitor
  [[ "$rc" != 0 || "$validation_status" == PASS ]] || rc=3
  record_exit "$rc" || rc=4
  if [[ "$rc" == 0 ]]; then
    if ! (cd -- "$RUN_ROOT" && mapfile -t files < <(manifest_names "$kind" "$SECTOR") && sha256sum -- "${files[@]}" > sha256.txt.tmp && mv -T -- sha256.txt.tmp sha256.txt && sha256sum --strict -c sha256.txt); then
      rc=4; validation_status=HASH_PUBLICATION_FAILED; record_exit "$rc"
    else
      if ! manifest_sha="$(hash_file "$RUN_ROOT/sha256.txt")" || [[ ! "$manifest_sha" =~ ^[0-9a-f]{64}$ ]]; then
        rc=4; validation_status=HASH_PUBLICATION_FAILED; record_exit "$rc"
      else
        for file in VALIDATED SUCCESS; do
          printf 'kind=%s\nsector=%s\nmanifest_sha256=%s\n' "$kind" "$SECTOR" "$manifest_sha" > "$RUN_ROOT/$file.tmp" && mv -T -- "$RUN_ROOT/$file.tmp" "$RUN_ROOT/$file" || { rc=4; break; }
        done
        [[ "$rc" == 0 ]] || { validation_status=MARKER_PUBLICATION_FAILED; record_exit "$rc"; }
      fi
    fi
  fi
  echo "production_exit=$rc validation_status=$validation_status run_root=$RUN_ROOT"
  exit "$rc"
}
bound_step() {
  local stage="$1"; shift
  srun --ntasks=1 --cpus-per-task="$SLURM_CPUS_PER_TASK" --cpu-bind=threads --mem-bind=local \
    bash -c 'printf "%s\n" "$SLURM_STEP_ID" > "$1"; shift; echo "step_host=$(hostname) step_id=$SLURM_STEP_ID"; taskset -pc "$$"; grep -E "Cpus_allowed_list|Mems_allowed_list" /proc/self/status; exec "$@"' \
    _ "$RUN_ROOT/${stage}_step.id" "$@"
}
production_main() {
  kind="$1"
  : "${SECTOR:?Set SECTOR}" "${RUN_ROOT:?Set RUN_ROOT}" "${SLURM_JOB_ID:?Run with sbatch}"
  [[ "$SECTOR" =~ ^[0-9]+$ ]] || fail "SECTOR must be an integer"
  if [[ "$kind" == spectrum ]]; then
    [[ "$SECTOR" -ge 14 && "$SECTOR" -le 20 && "$SLURM_CPUS_PER_TASK" == 96 ]] || fail "spectrum requires sector 14..20 and 96 physical cores"
    worker="$analysis_dir/so5_dqcp_sector_task.jl"; worker_sha="$spectrum_sha"
  else
    [[ "$SECTOR" -ge 5 && "$SECTOR" -le 8 && "$SLURM_CPUS_PER_TASK" == 256 ]] || fail "OPE requires sector 5..8 and 256 physical cores"
    worker="$analysis_dir/so5_dqcp_ope_block_clusterseu_20260903.jl"; worker_sha="$ope_sha"
  fi
  check_root_name "$RUN_ROOT"
  [[ ! -e "$RUN_ROOT" && ! -L "$RUN_ROOT" ]] || fail "RUN_ROOT already exists; never retry into partial output"
  mkdir -- "$RUN_ROOT"
  started_utc="$(date -u +%Y-%m-%dT%H:%M:%SZ)"; validation_status=NOT_RUN; monitor_pid=''
  trap production_exit EXIT
  printf 'kind=%s\nnm=10\nsector=%s\nstates=50\njob_id=%s\nnode=%s\nstarted_utc=%s\nallocated_physical_cores=%s\nomp_workers=48\nworker_sha256=%s\nhelper_sha256=%s\nvalidator_sha256=%s\nscript_sha256=%s\nope_include_sha256=%s\n' \
    "$kind" "$SECTOR" "$SLURM_JOB_ID" "$(hostname -s)" "$started_utc" "$SLURM_CPUS_PER_TASK" "$worker_sha" "$expected_helper_sha" "$validator_sha" "$(hash_file "$0")" "$ope_include_sha" > "$RUN_ROOT/launch.meta.tmp"
  mv -T -- "$RUN_ROOT/launch.meta.tmp" "$RUN_ROOT/launch.meta"
  [[ "$(hostname -s)" != example-node-384-4 ]] || fail "reserved AMD node must remain unused"
  [[ -x "$julia_bin" ]] || fail "missing Julia runtime"
  check_hash "$worker" "$worker_sha"
  check_hash "$validator" "$validator_sha"
  check_hash "$project_dir/Project.toml" 906491b9a4c59e98a52164d177d81881e83320708455fa296b5aaa621e6d3514
  check_hash "$project_dir/Manifest.toml" 228112484b05f8c6b640bcd55a760b326263a76f82f3c331d4fae4af5e79a92d
  [[ "$kind" != ope ]] || check_hash "$analysis_dir/so5_dqcp_ope.jl" "$ope_include_sha"
  # afterok is supplied by the submitter; never occupy Intel while polling a predecessor.
  if [[ "$kind" == spectrum && "$SECTOR" -gt 14 ]]; then
    : "${PREV_RUN_ROOT:?Set PREV_RUN_ROOT for spectrum afterok chain}"
    check_passed_root "$PREV_RUN_ROOT" spectrum "$((SECTOR - 1))"
  elif [[ "$kind" == ope && "$SECTOR" -ge 7 ]]; then
    : "${GATE5_ROOT:?Set GATE5_ROOT after independent review}" "${GATE6_ROOT:?Set GATE6_ROOT after independent review}"
    check_passed_root "$GATE5_ROOT" ope 5
    check_passed_root "$GATE6_ROOT" ope 6
  fi
  export JULIA_DEPOT_PATH="$shared_runtime/depot" JULIA_NUM_THREADS=1 JULIA_PKG_PRECOMPILE_AUTO=0
  export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
  export OMP_NUM_THREADS=48 OMP_DYNAMIC=FALSE OMP_PROC_BIND=spread OMP_PLACES=threads OMP_WAIT_POLICY=PASSIVE
  export OMP_DISPLAY_ENV=VERBOSE OMP_DISPLAY_AFFINITY=TRUE OMP_AFFINITY_FORMAT='level=%L thread=%i affinity=%A'
  lscpu; taskset -pc "$$"
  env | LC_ALL=C sort | grep -E '^(SLURM|OMP|JULIA|OPENBLAS|MKL|BLIS)_'
  start_monitor
  local julia_args=(--threads=1 --startup-file=no --compiled-modules=no --project="$project_dir")
  local worker_args=(--nm=10 --states=50 --v0=-0.9437 --sector-index="$SECTOR" --num-th=48 --eig-tol=1e-8 --ncv=110 --outdir="$RUN_ROOT")
  [[ "$kind" != ope ]] || worker_args+=(--stage=sector --save-all-states=true)
  validation_status=COMPUTING
  bound_step compute "$julia_bin" "${julia_args[@]}" "$worker" "${worker_args[@]}"
  validation_status=VALIDATING
  bound_step validation "$julia_bin" "${julia_args[@]}" "$validator" "$kind" "$SECTOR" "$RUN_ROOT" > "$RUN_ROOT/validation.log" 2>&1
  stop_monitor
  local step_id temporary
  step_id="$(< "$RUN_ROOT/compute_step.id")"
  [[ "$step_id" =~ ^[0-9]+$ ]] || fail "compute step id is not numeric"
  awk -F'|' -v id="$SLURM_JOB_ID.$step_id" '$1==id && $2+0>=1 && $4+0>0 {found=1} END {exit !found}' "$RUN_ROOT/sstat_live.log" || fail "no live numeric compute-step RSS evidence"
  for temporary in "$RUN_ROOT"/jl_*; do [[ ! -e "$temporary" && ! -L "$temporary" ]] || fail "unpublished temporary remains: $temporary"; done
  validation_status=PASS
}
