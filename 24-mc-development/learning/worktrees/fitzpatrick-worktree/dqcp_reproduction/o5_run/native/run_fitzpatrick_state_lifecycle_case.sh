#!/usr/bin/env bash
# One cold, full-point state-lifecycle case.  This script is deliberately
# variant-agnostic: the only behavioural input is the immutable generator
# snapshot supplied as SOURCE_DIR.
set -Eeuo pipefail

# PROJECT_DIR GATE_OPERATIONS_DIR SOURCE_DIR FRESH_RESULT_ROOT VARIANT N THREADS GROUP_SIZE
[[ $# -eq 8 ]] || {
  echo "usage: $0 PROJECT_DIR GATE_OPERATIONS_DIR SOURCE_DIR FRESH_RESULT_ROOT VARIANT N THREADS GROUP_SIZE" >&2
  exit 2
}

project=$(realpath -e -- "$1")
operations=$(realpath -e -- "$2")
source_dir=$(realpath -e -- "$3")
result_root=$4
variant=$5
nm=$6
threads=$7
group_size=$8

shared=/scratch/researcher/fuzzy_sphere_o5_paper_scale_20260829
fixed_project="$shared/versions/fitz_f7e1013/dqcp_reproduction"
results_parent="$shared/results/fitzpatrick_state_lifecycle_20260912"
julia=/cluster/releases/current/software/julia/1.11.7/bin/julia
depot="$shared/depot"

[[ "$project" == "$fixed_project" ]]
[[ "$(dirname -- "$operations")" == "$shared/versions" ]]
[[ "$source_dir" == "$shared/versions"/* && ! -L "$source_dir" ]]
[[ "$variant" == baseline || "$variant" == candidate ]]
[[ "$nm" == 6 || "$nm" == 7 ]]
[[ "$threads" == 48 && "$group_size" == 8 ]]
[[ -f "$project/Project.toml" && -f "$project/Manifest.toml" ]]
[[ -f "$operations/run_fitzpatrick_with_lib.jl" ]]
[[ -f "$operations/measure_n67_process.py" ]]
[[ -f "$operations/libfuzzified_vecprod_balanced.so" ]]
[[ -f "$source_dir/o5_fitzpatrick_generator.jl" ]]
[[ -x "$julia" && -d "$depot" ]]
[[ "$(realpath -e -- "$(dirname -- "$result_root")")" == "$results_parent" ]]
[[ "${result_root##*/}" =~ ^state_lifecycle_[a-z0-9][a-z0-9._-]{5,48}_n[67]_${variant}$ ]]
[[ ! -e "$result_root" && ! -L "$result_root" ]]

[[ "${SLURM_NTASKS:-0}" -eq 1 ]]
[[ "${SLURM_CPUS_PER_TASK:-0}" -eq "$threads" ]]
[[ "${SLURM_JOB_NUM_NODES:-0}" -eq 1 ]]
[[ "${SLURM_THREADS_PER_CORE:-0}" -eq 1 ]]
[[ "${SLURM_JOB_PARTITION:-}" == normal ]]
[[ -z "${SLURM_ARRAY_JOB_ID:-}" && -z "${SLURM_ARRAY_TASK_ID:-}" ]]

verify_available_manifest() {
  local directory=$1 manifest
  for manifest in snapshot.sha256 source.sha256 operations.sha256; do
    if [[ -f "$directory/$manifest" ]]; then
      (cd -- "$directory" && sha256sum --strict -c "$manifest")
    fi
  done
}

resolve_job_cgroup() {
  local relative candidate
  relative=$(awk -F: '$1 == "0" {print $3}' /proc/self/cgroup)
  [[ -n "$relative" && "$relative" == /* ]]
  candidate="/sys/fs/cgroup$relative"
  while [[ "${candidate%/*}" != */slurmstepd.scope ]]; do
    [[ "$candidate" != /sys/fs/cgroup && "$candidate" != / ]] || return 1
    candidate=${candidate%/*}
  done
  [[ -d "$candidate" ]]
  printf '%s' "$candidate"
}

capture_cgroup() {
  local output=$1 sample=${2:--} key event value allowed
  allowed=${selected_cpu_list:-}
  if [[ "$sample" != - && -f "$sample" ]]; then
    allowed=$(awk -F= '$1 == "task.cpus_allowed_list" {print $2}' "$sample")
  fi
  [[ -n "$allowed" ]]
  {
    date -u +captured_utc=%Y-%m-%dT%H:%M:%SZ
    printf 'cgroup_path=%s\ntask.cpus_allowed_list=%s\n' "$job_cgroup" "$allowed"
    for key in memory.current memory.peak memory.max memory.swap.current memory.swap.peak; do
      [[ -r "$job_cgroup/$key" ]]
      printf '%s=%s\n' "$key" "$(<"$job_cgroup/$key")"
    done
    for event in low high max oom oom_kill oom_group_kill; do
      value=$(awk -v key="$event" '$1 == key {print $2}' "$job_cgroup/memory.events")
      [[ "$value" =~ ^[0-9]+$ ]]
      printf 'memory.events.%s=%s\n' "$event" "$value"
    done
    for key in cpuset.cpus.effective cpuset.mems.effective; do
      [[ -r "$job_cgroup/$key" ]]
      printf '%s=%s\n' "$key" "$(<"$job_cgroup/$key")"
    done
  } >"$output.tmp"
  mv -T -- "$output.tmp" "$output"
}

expand_cpu_list() {
  local spec=$1 token first last cpu
  local -a parts
  local IFS=,
  read -r -a parts <<<"$spec"
  for token in "${parts[@]}"; do
    if [[ "$token" == *-* ]]; then
      first=${token%-*}; last=${token#*-}
      [[ "$first" =~ ^[0-9]+$ && "$last" =~ ^[0-9]+$ && "$last" -ge "$first" ]]
      for ((cpu=first; cpu<=last; ++cpu)); do printf '%s\n' "$cpu"; done
    else
      [[ "$token" =~ ^[0-9]+$ ]]; printf '%s\n' "$token"
    fi
  done
}

# The Slurm cpuset is authoritative.  Select one socket that has all 48
# *physical* cores inside that cpuset; never assume that CPUs 0--47 exist or
# are assigned to this job.
select_socket_local_places() {
  local allowed_spec topology allowed_file selected_socket cpu count
  local -a allowed expanded sockets selected places
  allowed_spec=$(awk '$1 == "Cpus_allowed_list:" {print $2}' /proc/self/status)
  [[ -n "$allowed_spec" ]]
  mapfile -t expanded < <(expand_cpu_list "$allowed_spec")
  [[ ${#expanded[@]} -ge "$threads" ]]
  topology=$(mktemp); allowed_file=$(mktemp)
  trap 'rm -f -- "$topology" "$allowed_file"' RETURN
  printf '%s\n' "${expanded[@]}" >"$allowed_file"
  lscpu -p=CPU,CORE,SOCKET >"$topology"
  mapfile -t sockets < <(awk -F, '
    NR == FNR { ok[$1]=1; next }
    !/^#/ && ($1 in ok) { print $3 }
  ' "$allowed_file" "$topology" | sort -nu)
  for selected_socket in "${sockets[@]}"; do
    mapfile -t selected < <(awk -F, -v s="$selected_socket" '
      NR == FNR { ok[$1]=1; next }
      !/^#/ && ($1 in ok) && $3 == s { k=$3 ":" $2; if (!seen[k]++) print $1 }
    ' "$allowed_file" "$topology")
    if [[ ${#selected[@]} -ge "$threads" ]]; then break; fi
    selected=()
  done
  [[ ${#selected[@]} -ge "$threads" ]]
  selected=("${selected[@]:0:threads}")
  places=()
  for cpu in "${selected[@]}"; do places+=("{$cpu}"); done
  local IFS=,
  selected_cpu_list="${selected[*]}"
  omp_places="${places[*]}"
  selected_socket_id=$selected_socket
  allocation_cpu_list=$allowed_spec
  count=${#selected[@]}
  [[ "$count" -eq "$threads" ]]
}

mkdir -- "$result_root"
phase=initialization
finish() {
  local rc=$?
  trap - EXIT
  {
    printf 'exit_code=%s\nlast_phase=%s\n' "$rc" "$phase"
    date -u +finished_utc=%Y-%m-%dT%H:%M:%SZ
  } >"$result_root/exit.meta.tmp"
  mv -T -- "$result_root/exit.meta.tmp" "$result_root/exit.meta"
  exit "$rc"
}
trap finish EXIT

phase=manifest-verification
verify_available_manifest "$operations" >"$result_root/operations_manifest.log"
verify_available_manifest "$source_dir" >"$result_root/source_manifest.log"
sha256sum -- "$project/Project.toml" "$project/Manifest.toml" \
  "$source_dir/o5_fitzpatrick_generator.jl" "$operations/libfuzzified_vecprod_balanced.so" \
  "$operations/run_fitzpatrick_with_lib.jl" "$operations/measure_n67_process.py" \
  >"$result_root/input_hashes.sha256"

phase=topology-selection
select_socket_local_places
job_cgroup=$(resolve_job_cgroup)
capture_cgroup "$result_root/cgroup_before.meta"
set +u
source /etc/profile.d/modules.sh
module purge
module_load_status=0
module load julia/1.11.7 || module_load_status=$?
set -u
julia_version=$($julia --version)
[[ "$julia_version" == "julia version 1.11.7" ]]
{
  printf 'job_id=%s\nnode=%s\npartition=%s\nvariant=%s\nsource_dir=%s\nsource_id=%s\n' \
    "$SLURM_JOB_ID" "$(hostname -s)" "$SLURM_JOB_PARTITION" "$variant" "$source_dir" "${source_dir##*/}"
  printf 'nm=%s\nthreads=%s\ngroup_size=%s\n' "$nm" "$threads" "$group_size"
  printf 'stage=point\nfull_cold_pipeline_solves=7\n'
  printf 'nstates=24\ntarget_nstates=48\nanchor_nstates=64\nscale=current\nscalar_delta_max=4.2\neig_tol=1e-8\nncv=0\nnum_th=48\n'
  printf 'kernel=grouped-reuse\nreuse_dso=%s\n' "$operations/libfuzzified_vecprod_balanced.so"
  printf 'allocation_cpu_list=%s\nselected_cpu_list=%s\nselected_socket=%s\nomp_places=%s\nomp_proc_bind=close\n' \
    "$allocation_cpu_list" "$selected_cpu_list" "$selected_socket_id" "$omp_places"
  printf 'batch_affinity=%s\n' "$(taskset -pc $$ 2>&1 | tr '\n' ' ')"
  printf 'project_realpath=%s\nsource_realpath=%s\noperations_realpath=%s\n' "$project" "$source_dir" "$operations"
  printf 'julia_configured=%s\njulia_realpath=%s\n' "$julia" "$(realpath -e -- "$julia")"
  printf 'module_load_status=%s\n%s\n' "$module_load_status" "$julia_version"
  module list 2>&1 || true
  lscpu -e=CPU,CORE,SOCKET,NODE,ONLINE
  printf '\n/proc/self/status\n'; grep -E 'Cpus_allowed_list|Mems_allowed_list' /proc/self/status
  printf '\n/proc/self/cgroup\n'; cat /proc/self/cgroup
} >"$result_root/launch_topology.log" 2>&1

export JULIA_DEPOT_PATH="$depot" JULIA_PKG_PRECOMPILE_AUTO=0 JULIA_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export OMP_NUM_THREADS="$threads" OMP_DYNAMIC=FALSE OMP_PLACES="$omp_places" OMP_PROC_BIND=close OMP_WAIT_POLICY=PASSIVE
export OMP_DISPLAY_AFFINITY=TRUE
export FITZPATRICK_GENERATOR="$source_dir/o5_fitzpatrick_generator.jl"
export FITZPATRICK_SHIM="$operations/libfuzzified_vecprod_balanced.so"
export FUZZIFIED_VEC_KERNEL=grouped-reuse FUZZIFIED_VEC_GROUP_SIZE="$group_size"
unset FUZZIFIED_VEC_VALIDATE_CSC
export N67_JOB_CGROUP="$job_cgroup" N67_RESOURCE_SAMPLE_OUT="$result_root/cgroup_sample.meta"

phase=cold-full-point
taskset -c "$selected_cpu_list" python3 -B "$operations/measure_n67_process.py" \
  "$julia" --compiled-modules=no --startup-file=no --threads=1 --project="$project" \
  "$operations/run_fitzpatrick_with_lib.jl" \
  --nms="$nm" --u1=0.197 --h1=-0.0985 \
  --nstates=24 --target-nstates=48 --anchor-nstates=64 \
  --scale=current --scalar-delta-max=4.2 --eig-tol=1e-8 --ncv=0 --num-th=48 \
  --cache-dir="$result_root/cache" --outdir="$result_root/out" --stage=point \
  >"$result_root/phase.stdout" 2>"$result_root/solver.stderr"

phase=post-run-telemetry
capture_cgroup "$result_root/cgroup_after.meta" "$result_root/cgroup_sample.meta"
{
  date -u +captured_utc=%Y-%m-%dT%H:%M:%SZ
  scontrol show job -o "$SLURM_JOB_ID"
  sstat -j "$SLURM_JOB_ID" --allsteps --format=JobID,AveCPU,AveRSS,MaxRSS,MaxVMSize,MaxDiskRead,MaxDiskWrite -P || true
} >"$result_root/postrun_slurm.log" 2>&1
phase=completed
