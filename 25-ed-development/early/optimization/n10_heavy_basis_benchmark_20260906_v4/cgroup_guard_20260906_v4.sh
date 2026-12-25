#!/usr/bin/env bash
set -euo pipefail
umask 077

pid=
pgid=
cgroup=
ready=
log=
limit_bytes=
for argument in "$@"; do
  case "$argument" in
    --pid=*) pid=${argument#*=} ;;
    --pgid=*) pgid=${argument#*=} ;;
    --cgroup=*) cgroup=${argument#*=} ;;
    --ready=*) ready=${argument#*=} ;;
    --log=*) log=${argument#*=} ;;
    --limit-bytes=*) limit_bytes=${argument#*=} ;;
    *) exit 2 ;;
  esac
done

[[ "$pid" =~ ^[1-9][0-9]*$ && "$pgid" =~ ^[1-9][0-9]*$ && "$limit_bytes" =~ ^[1-9][0-9]*$ ]] || exit 2
[[ "$cgroup" == /sys/fs/cgroup/* && "$cgroup" != /sys/fs/cgroup && -d "$cgroup" && -n "$ready" && -n "$log" ]] || exit 2
cgroup=$(realpath -e -- "$cgroup")
relative=$(awk -F:: '$1=="0" {print $2; exit}' "/proc/$pid/cgroup")
[[ -n "$relative" && "$relative" != / ]] || exit 3
actual=$(realpath -e -- "/sys/fs/cgroup/${relative#/}")
[[ "$actual" == "$cgroup" ]] || exit 3

printf 'current_bytes\tpeak_bytes\tswap_current_bytes\toom\toom_kill\toom_group_kill\tcgroup\n' > "$log"
printf '%s\n' "$cgroup" > "$ready"

sample_and_enforce() {
  [[ -r "$cgroup/memory.current" && -r "$cgroup/memory.peak" && -r "$cgroup/memory.swap.current" && -r "$cgroup/memory.events" ]] || return 3
  local current peak swap oom oom_kill oom_group_kill
  current=$(<"$cgroup/memory.current")
  peak=$(<"$cgroup/memory.peak")
  swap=$(<"$cgroup/memory.swap.current")
  oom=$(awk '/^oom / {print $2}' "$cgroup/memory.events")
  oom_kill=$(awk '/^oom_kill / {print $2}' "$cgroup/memory.events")
  oom_group_kill=$(awk '/^oom_group_kill / {print $2}' "$cgroup/memory.events")
  [[ -n "$oom_group_kill" ]] || oom_group_kill=0
  [[ "$current" =~ ^[0-9]+$ && "$peak" =~ ^[0-9]+$ && "$swap" =~ ^[0-9]+$ && "$oom" =~ ^[0-9]+$ && "$oom_kill" =~ ^[0-9]+$ && "$oom_group_kill" =~ ^[0-9]+$ ]] || return 3
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$current" "$peak" "$swap" "$oom" "$oom_kill" "$oom_group_kill" "$cgroup" >> "$log"
  if (( current > limit_bytes || peak > limit_bytes || swap != 0 || oom != 0 || oom_kill != 0 || oom_group_kill != 0 )); then
    kill -TERM -- "-$pgid" 2>/dev/null || true
    sleep 1
    kill -KILL -- "-$pgid" 2>/dev/null || true
    return 42
  fi
}

while kill -0 "$pid" 2>/dev/null; do
  sample_and_enforce || exit $?
  sleep 1
done
if [[ -d "$cgroup" ]]; then
  sample_and_enforce || exit $?
fi
