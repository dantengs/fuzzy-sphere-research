#!/usr/bin/env bash
set -euo pipefail
umask 077
pid=; pgid=; ready=; log=; kill_at=330; supplied_cgroup=
for a in "$@"; do case "$a" in
  --pid=*) pid=${a#*=};; --pgid=*) pgid=${a#*=};; --ready=*) ready=${a#*=};;
  --log=*) log=${a#*=};; --kill-at-gib=*) kill_at=${a#*=};; --cgroup=*) supplied_cgroup=${a#*=};; *) exit 2;;
esac; done
[[ "$pid" =~ ^[1-9][0-9]*$ && "$pgid" =~ ^[1-9][0-9]*$ && -n "$ready" && -n "$log" ]] || exit 2
resolve_cgroup() {
  local rel path
  rel=$(awk -F:: '$1=="0" {print $2;exit}' "/proc/$1/cgroup")
  [[ -n "$rel" && "$rel" != / ]] || { echo "root/no unified cgroup forbidden" >&2; return 1; }
  path="/sys/fs/cgroup/${rel#/}"
  [[ -d "$path" && "$path" != /sys/fs/cgroup ]] || return 1
  # A leaf named slurmstepd.scope is intentionally valid; never infer a parent
  # cgroup from a job-name pattern and never fall back to /sys/fs/cgroup.
  realpath -e -- "$path"
}
if [[ -n "$supplied_cgroup" ]]; then
  [[ "$supplied_cgroup" == /sys/fs/cgroup/* && "$supplied_cgroup" != /sys/fs/cgroup && -d "$supplied_cgroup" ]] || exit 3
  cg=$(realpath -e -- "$supplied_cgroup")
else
  [[ "$pid" =~ ^[1-9][0-9]*$ ]] || exit 2
  cg=$(resolve_cgroup "$pid") || exit 3
fi
printf 'schema\tcurrent_bytes\tpeak_bytes\tswap_current\toom_kill\tcgroup\n' > "$log"
printf '%s\n' "$cg" > "$ready"
limit=$((kill_at*1024*1024*1024))
while kill -0 "$pid" 2>/dev/null; do
  cur=$(<"$cg/memory.current"); peak=$(<"$cg/memory.peak"); swap=$(<"$cg/memory.swap.current")
  oom=$(awk '/oom_kill / {print $2}' "$cg/memory.events")
  printf 'dqcp-n10-heavy-basis-benchmark/20260906-v3\t%s\t%s\t%s\t%s\t%s\n' "$cur" "$peak" "$swap" "$oom" "$cg" >> "$log"
  if ((cur>limit || swap!=0 || oom!=0)); then kill -TERM -- "-$pgid" 2>/dev/null || true; sleep 1; kill -KILL -- "-$pgid" 2>/dev/null || true; exit 42; fi
  sleep 1
done
