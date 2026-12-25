#!/usr/bin/env bash
set -euo pipefail

# PROJECT_DIR OPERATIONS_DIR RESULT_DIR CELL NM SECTOR THREADS GROUP_SIZE WARMUP REPEATS STREAM_ELEMENTS [PHASE]
[[ $# == 11 || $# == 12 ]]
project=$(realpath -e -- "$1")
operations=$(realpath -e -- "$2")
result_dir=$(realpath -e -- "$3")
cell=$4
nm=$5
sector=$6
threads=$7
group_size=$8
warmup=$9
repeats=${10}
stream_elements=${11}
phase=${12:-full}
[[ "$nm" -ge 6 && "$nm" -le 10 ]]
[[ "$threads" -ge 1 && "$group_size" -ge 1 ]]
case "$phase" in
  full) [[ "$warmup" -eq 1 && "$repeats" -eq 3 ]] ;;
  stream-only-extension) [[ "$warmup" -eq 1 && "$repeats" -eq 2 ]] ;;
  *) echo "PHASE must be full or stream-only-extension" >&2; exit 2 ;;
esac
[[ "$stream_elements" -ge 1048576 ]]
[[ "${SLURM_NTASKS:-0}" -eq 1 ]]
[[ "${SLURM_CPUS_PER_TASK:-0}" -eq "$threads" ]]
[[ "${SLURM_JOB_NUM_NODES:-0}" -eq 1 ]]
[[ "${SLURM_THREADS_PER_CORE:-0}" -eq 1 ]]

case "$cell" in
  one-close) omp_bind=close; expected_sockets=1 ;;
  one-spread) omp_bind=spread; expected_sockets=1 ;;
  two-close) omp_bind=close; expected_sockets=2 ;;
  two-spread) omp_bind=spread; expected_sockets=2 ;;
  *) echo "CELL must be one-close, one-spread, two-close, or two-spread" >&2; exit 2 ;;
esac

record_cgroup_snapshot() {
  local label=$1
  local output="$result_dir/cgroup.${cell}.${label}.txt"
  local relative current level metric
  : >"$output"
  printf 'label=%s\ncell=%s\npid=%s\n' "$label" "$cell" "$$" >>"$output"
  if [[ -f /sys/fs/cgroup/cgroup.controllers ]]; then
    relative=$(awk -F: '$1 == "0" {print $3}' /proc/self/cgroup)
    current=$(realpath -m -- "/sys/fs/cgroup${relative}")
    printf 'cgroup_version=2\nself_path=%s\n' "$current" >>"$output"
    for level in 0 1 2 3; do
      [[ "$current" == /sys/fs/cgroup* ]] || break
      printf 'level=%s path=%s\n' "$level" "$current" >>"$output"
      for metric in memory.current memory.peak memory.max cpuset.cpus.effective; do
        if [[ -r "$current/$metric" ]]; then
          printf '%s=%s\n' "$metric" "$(<"$current/$metric")" >>"$output"
        fi
      done
      [[ "$current" != /sys/fs/cgroup ]] || break
      current=$(dirname -- "$current")
    done
  else
    printf 'cgroup_version=unsupported\n' >>"$output"
  fi
}

expand_cpu_list() {
  local spec=$1 token start end cpu
  local -a tokens
  local IFS=,
  read -r -a tokens <<<"$spec"
  for token in "${tokens[@]}"; do
    if [[ "$token" == *-* ]]; then
      start=${token%-*}
      end=${token#*-}
      [[ "$start" =~ ^[0-9]+$ && "$end" =~ ^[0-9]+$ ]]
      [[ "$end" -ge "$start" ]]
      for ((cpu=start; cpu<=end; ++cpu)); do
        printf '%s\n' "$cpu"
      done
    else
      [[ "$token" =~ ^[0-9]+$ ]]
      printf '%s\n' "$token"
    fi
  done
}

build_explicit_places() {
  local topology allowed_file allowed_spec socket0 socket1 minimum_count
  local cpu index candidate_socket required_per_socket core_count
  local -a socket_ids eligible_sockets socket0_cpus socket1_cpus
  local -a place_parts allowed_cpus allowed_cpus_expanded
  allowed_spec=$(awk '$1 == "Cpus_allowed_list:" {print $2}' /proc/self/status)
  [[ -n "$allowed_spec" ]]
  mapfile -t allowed_cpus_expanded < <(expand_cpu_list "$allowed_spec")
  [[ "${#allowed_cpus_expanded[@]}" -ge "$threads" ]]
  topology=$(mktemp)
  allowed_file=$(mktemp)
  printf '%s\n' "${allowed_cpus_expanded[@]}" >"$allowed_file"
  lscpu -p=CPU,CORE,SOCKET >"$topology"
  mapfile -t socket_ids < <(
    awk -F, '
      NR == FNR { allowed[$1] = 1; next }
      !/^#/ && ($1 in allowed) { print $3 }
    ' "$allowed_file" "$topology" | sort -nu
  )
  [[ "${#socket_ids[@]}" -ge "$expected_sockets" ]]
  if [[ "$expected_sockets" -eq 1 ]]; then
    required_per_socket=$threads
  else
    required_per_socket=$((threads / 2))
  fi
  for candidate_socket in "${socket_ids[@]}"; do
    core_count=$(awk -F, -v socket="$candidate_socket" '
      NR == FNR { allowed[$1] = 1; next }
      !/^#/ && ($1 in allowed) && $3 == socket {
        key=$3 ":" $2
        if (!seen[key]++) ++count
      }
      END { print count + 0 }
    ' "$allowed_file" "$topology")
    if [[ "$core_count" -ge "$required_per_socket" ]]; then
      eligible_sockets+=("$candidate_socket")
    fi
  done
  [[ "${#eligible_sockets[@]}" -ge "$expected_sockets" ]]
  socket0=${eligible_sockets[0]}
  mapfile -t socket0_cpus < <(
    awk -F, -v socket="$socket0" '
      NR == FNR { allowed[$1] = 1; next }
      !/^#/ && ($1 in allowed) && $3 == socket {
        key=$3 ":" $2
        if (!seen[key]++) print $1
      }
    ' "$allowed_file" "$topology"
  )
  if [[ "$expected_sockets" -eq 1 ]]; then
    [[ "${#socket0_cpus[@]}" -ge "$threads" ]]
    allowed_cpus=("${socket0_cpus[@]}")
    for cpu in "${socket0_cpus[@]}"; do
      place_parts+=("{$cpu}")
    done
  else
    [[ "$threads" -eq $((2 * (threads / 2))) ]]
    socket1=${eligible_sockets[1]}
    mapfile -t socket1_cpus < <(
      awk -F, -v socket="$socket1" '
        NR == FNR { allowed[$1] = 1; next }
        !/^#/ && ($1 in allowed) && $3 == socket {
          key=$3 ":" $2
          if (!seen[key]++) print $1
        }
      ' "$allowed_file" "$topology"
    )
    minimum_count=${#socket0_cpus[@]}
    if [[ "${#socket1_cpus[@]}" -lt "$minimum_count" ]]; then
      minimum_count=${#socket1_cpus[@]}
    fi
    [[ "$minimum_count" -ge $((threads / 2)) ]]
    for ((index=0; index<minimum_count; ++index)); do
      allowed_cpus+=("${socket0_cpus[index]}" "${socket1_cpus[index]}")
      place_parts+=("{${socket0_cpus[index]}}" "{${socket1_cpus[index]}}")
    done
  fi
  rm -- "$topology" "$allowed_file"
  local IFS=,
  numa_allowed_cpu_list=$allowed_spec
  numa_cpu_list="${allowed_cpus[*]}"
  numa_places="${place_parts[*]}"
  numa_place_count=${#place_parts[@]}
}

if [[ "${O5_NUMA_INNER:-0}" != 1 ]]; then
  script=$(realpath -e -- "$0")
  build_explicit_places
  record_cgroup_snapshot before
  set +e
  O5_NUMA_INNER=1 \
  O5_NUMA_ALLOWED_CPU_LIST="$numa_allowed_cpu_list" \
  O5_NUMA_CPU_LIST="$numa_cpu_list" \
  O5_NUMA_PLACES="$numa_places" \
  O5_NUMA_PLACE_COUNT="$numa_place_count" \
    taskset -c "$numa_cpu_list" "$script" "$@"
  status=$?
  set -e
  record_cgroup_snapshot after
  printf 'taskset_exit_code=%s\n' "$status" >"$result_dir/exit.${cell}.txt"
  exit "$status"
fi

[[ -n "${O5_NUMA_ALLOWED_CPU_LIST:-}" ]]
[[ -n "${O5_NUMA_CPU_LIST:-}" ]]
[[ -n "${O5_NUMA_PLACES:-}" ]]
[[ "${O5_NUMA_PLACE_COUNT:-0}" -ge "$threads" ]]

case_root="$result_dir/$cell"
mkdir -- "$case_root"
{
  printf 'cell=%s\nexpected_sockets=%s\nomp_proc_bind=%s\n' \
    "$cell" "$expected_sockets" "$omp_bind"
  printf 'nm=%s\nsector=%s\nthreads=%s\ngroup_size=%s\n' \
    "$nm" "$sector" "$threads" "$group_size"
  printf 'phase=%s\n' "$phase"
  printf 'job_id=%s\nstep_id=%s\nnode=%s\n' \
    "${SLURM_JOB_ID:-}" "${SLURM_STEP_ID:-}" "${SLURMD_NODENAME:-}"
  printf 'launch=single-node-openmp-no-mpi\n'
  printf 'topology_selection=explicit-physical-core-places\n'
  printf 'allocation_cpu_list=%s\n' "$O5_NUMA_ALLOWED_CPU_LIST"
  printf 'selected_cpu_list=%s\nselected_place_count=%s\n' \
    "$O5_NUMA_CPU_LIST" "$O5_NUMA_PLACE_COUNT"
  grep -E 'Cpus_allowed_list|Mems_allowed_list' /proc/self/status
  taskset -pc "$$" 2>&1 || true
  lscpu -e=CPU,CORE,SOCKET,NODE,ONLINE
} >"$case_root/launch.txt"

source /etc/profile.d/modules.sh
module purge
module load julia/1.11.7
export JULIA_DEPOT_PATH=/scratch/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot
export JULIA_PKG_PRECOMPILE_AUTO=0 JULIA_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export OMP_NUM_THREADS=$threads OMP_DYNAMIC=FALSE
export OMP_PLACES="$O5_NUMA_PLACES" OMP_PROC_BIND=$omp_bind OMP_WAIT_POLICY=PASSIVE
export OMP_DISPLAY_AFFINITY=TRUE
export FITZPATRICK_SHIM="$operations/libfuzzified_vecprod_balanced.so"
export FUZZIFIED_VEC_KERNEL=grouped-reuse
export FUZZIFIED_VEC_GROUP_SIZE=$group_size
unset FUZZIFIED_VEC_VALIDATE_CSC

time_prefix=()
if [[ -x /usr/bin/time ]]; then
  time_prefix=(/usr/bin/time -v -o "$case_root/time.stream.txt")
fi
"${time_prefix[@]}" "$operations/stream_triad_openmp" \
  "$threads" "$stream_elements" "$warmup" "$repeats" "$expected_sockets" \
  >"$case_root/stream.out" 2>"$case_root/stream.err"

if [[ "$phase" == stream-only-extension ]]; then
  exit 0
fi

time_prefix=()
if [[ -x /usr/bin/time ]]; then
  time_prefix=(/usr/bin/time -v -o "$case_root/time.probe.txt")
fi
exec "${time_prefix[@]}" julia --compiled-modules=no --startup-file=no --threads=1 \
  --project="$project" "$operations/benchmark_fuzzified_vecprod.jl" \
  --nm="$nm" --sector="$sector" --threads="$threads" \
  --kernel=grouped-reuse --shim="$operations/libfuzzified_vecprod_balanced.so" \
  --group-size="$group_size" --warmup="$warmup" --repeats="$repeats" \
  --reference-repeats=0 --validate=false \
  >"$case_root/probe.out" 2>"$case_root/probe.err"
