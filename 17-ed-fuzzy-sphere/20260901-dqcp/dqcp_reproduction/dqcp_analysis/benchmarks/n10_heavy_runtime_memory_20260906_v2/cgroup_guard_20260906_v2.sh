#!/usr/bin/env bash
set -euo pipefail

schema=dqcp-n10-heavy-runtime-memory-benchmark/20260906-v2
amber_bytes=$((330 * 1024 * 1024 * 1024))
hard_bytes=$((340 * 1024 * 1024 * 1024))
target_pid=
target_pgid=
log_path=
ready_path=
cgroup_dir=
interval=2

for arg in "$@"; do
  case "$arg" in
    --pid=*) target_pid=${arg#*=} ;;
    --pgid=*) target_pgid=${arg#*=} ;;
    --log=*) log_path=${arg#*=} ;;
    --ready=*) ready_path=${arg#*=} ;;
    --cgroup-dir=*) cgroup_dir=${arg#*=} ;;
    --interval=*) interval=${arg#*=} ;;
    *) echo "unknown guard argument: $arg" >&2; exit 2 ;;
  esac
done

[[ "$target_pid" =~ ^[1-9][0-9]*$ && "$target_pgid" =~ ^[1-9][0-9]*$ ]] || {
  echo "guard requires numeric pid and pgid" >&2; exit 2;
}
[[ -n "$log_path" && ! -e "$log_path" && ! -L "$log_path" ]] || {
  echo "guard log must be a new path" >&2; exit 2;
}
[[ -n "$ready_path" && ! -e "$ready_path" && ! -L "$ready_path" ]] || {
  echo "guard ready marker must be a new path" >&2; exit 2;
}

resolve_cgroup_dir() {
  local pid=$1 line relative cursor parent job_id
  line=$(awk -F: '$1=="0" && $2=="" {print $3; exit}' "/proc/$pid/cgroup")
  [[ -n "$line" ]] || return 2
  relative=${line#/}
  cursor="/sys/fs/cgroup/$relative"
  [[ -d "$cursor" ]] || return 2
  job_id=${SLURM_JOB_ID:-}
  while [[ "$cursor" == /sys/fs/cgroup* ]]; do
    if [[ -n "$job_id" && "${cursor##*/}" == "job_$job_id" && -f "$cursor/memory.current" ]]; then
      printf '%s\n' "$cursor"
      return 0
    fi
    parent=${cursor%/*}
    # Newer Slurm/systemd deployments may use an opaque per-job scope below
    # slurmstepd.scope instead of a job_<id> directory.  This ancestor covers
    # step_batch and every srun step, whereas the PID leaf covers only one task.
    if [[ "${parent##*/}" == slurmstepd.scope && -f "$cursor/memory.current" ]]; then
      printf '%s\n' "$cursor"
      return 0
    fi
    [[ "$cursor" == /sys/fs/cgroup ]] && break
    cursor=${cursor%/*}
    [[ -n "$cursor" ]] || cursor=/
  done
  [[ -z "$job_id" ]] || return 2
  printf '%s\n' "/sys/fs/cgroup/$relative"
}

if [[ -z "$cgroup_dir" ]]; then
  cgroup_dir=$(resolve_cgroup_dir "$target_pid") || {
    echo "unable to resolve a cgroup-v2 directory for pid $target_pid" >&2; exit 3;
  }
fi
[[ -d "$cgroup_dir" && -r "$cgroup_dir/memory.current" && -r "$cgroup_dir/memory.peak" && \
   -r "$cgroup_dir/memory.events" && -r "$cgroup_dir/memory.swap.current" ]] || {
  echo "required cgroup-v2 memory telemetry unavailable: $cgroup_dir" >&2; exit 3;
}

own_pgid=$(ps -o pgid= -p $$ | tr -d ' ')
[[ "$own_pgid" != "$target_pgid" ]] || {
  echo "refuse to guard own process group" >&2; exit 3;
}

mkdir -p -- "$(dirname -- "$log_path")"
printf 'schema\tunix_s\tcurrent_bytes\tpeak_bytes\tobserved_bytes\tswap_current_bytes\toom\toom_kill\toom_group_kill\tband\taction\tcgroup\n' > "$log_path"

sample() {
  local current peak observed swap_current oom oom_kill oom_group_kill band action now failure_code
  current=$(<"$cgroup_dir/memory.current")
  peak=$(<"$cgroup_dir/memory.peak")
  swap_current=$(<"$cgroup_dir/memory.swap.current")
  oom=$(awk '$1=="oom" {print $2; found=1} END {if(!found) print 0}' "$cgroup_dir/memory.events")
  oom_kill=$(awk '$1=="oom_kill" {print $2; found=1} END {if(!found) print 0}' "$cgroup_dir/memory.events")
  oom_group_kill=$(awk '$1=="oom_group_kill" {print $2; found=1} END {if(!found) print 0}' "$cgroup_dir/memory.events")
  [[ "$current" =~ ^[0-9]+$ && "$peak" =~ ^[0-9]+$ && "$swap_current" =~ ^[0-9]+$ && \
     "$oom" =~ ^[0-9]+$ && "$oom_kill" =~ ^[0-9]+$ && "$oom_group_kill" =~ ^[0-9]+$ ]] || return 3
  (( current > peak )) && observed=$current || observed=$peak
  band=PASS; action=continue; failure_code=0
  if (( observed > hard_bytes )); then
    band=HARD_ABORT; action=terminate_test_process_group; failure_code=42
  elif (( swap_current > 0 || oom > 0 || oom_kill > 0 || oom_group_kill > 0 )); then
    band=HOLD; action=terminate_test_process_group; failure_code=43
  elif (( observed > amber_bytes )); then
    band=AMBER
  fi
  now=$(date +%s)
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
    "$schema" "$now" "$current" "$peak" "$observed" "$swap_current" "$oom" "$oom_kill" \
    "$oom_group_kill" "$band" "$action" "$cgroup_dir" >> "$log_path"
  if (( failure_code != 0 )); then
    kill -TERM -- "-$target_pgid" 2>/dev/null || true
    for _ in 1 2 3 4 5; do
      kill -0 "$target_pid" 2>/dev/null || return "$failure_code"
      sleep 1
    done
    kill -KILL -- "-$target_pgid" 2>/dev/null || true
    return "$failure_code"
  fi
}

sample || exit $?
printf '%s\n' "$cgroup_dir" > "$ready_path"
while kill -0 "$target_pid" 2>/dev/null; do
  sample || exit $?
  sleep "$interval"
done
sample || {
  rc=$?
  [[ $rc -eq 42 || $rc -eq 43 ]] && exit "$rc"
  exit "$rc"
}
