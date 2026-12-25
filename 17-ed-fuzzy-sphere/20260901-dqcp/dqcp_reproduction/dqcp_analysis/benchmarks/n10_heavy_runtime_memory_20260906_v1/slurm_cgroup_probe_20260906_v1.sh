#!/usr/bin/env bash
#SBATCH --job-name=dqcp-n10-cgroup-probe-v1
#SBATCH --partition=short
#SBATCH --constraint=intel
#SBATCH --exclude=example-node-384-4
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
set -euo pipefail
umask 077

: "${DQCP_BENCH_SCRIPT_DIR:?deployed benchmark script directory required}"
[[ ! -L "$DQCP_BENCH_SCRIPT_DIR" ]] || { echo "benchmark script directory must not be a symlink" >&2; exit 2; }
script_dir=$(realpath -e -- "$DQCP_BENCH_SCRIPT_DIR")
[[ "${script_dir##*/}" == n10_heavy_runtime_memory_20260906_v1 ]] || {
  echo "invalid benchmark script directory: $script_dir" >&2; exit 2;
}
guard="$script_dir/cgroup_guard_20260906_v1.sh"
[[ -x "$guard" ]] || { echo "missing executable cgroup guard: $guard" >&2; exit 2; }
probe_root=${DQCP_BENCH_PROBE_ROOT:?benchmark probe root required}
probe_root=$(realpath -m -- "$probe_root")
[[ "${probe_root##*/}" == probes ]] || {
  echo "probe root basename must be probes" >&2; exit 2;
}
[[ ! -L "$probe_root" ]] || { echo "probe root must not be a symlink" >&2; exit 2; }
[[ "$(hostname -s)" != example-node-384-4 ]] || {
  echo "reserved node is forbidden" >&2; exit 2;
}

run_root="$probe_root/${SLURM_JOB_ID:?}"
[[ ! -e "$run_root" && ! -L "$run_root" ]] || {
  echo "refuse existing probe root" >&2; exit 2;
}
mkdir -p -- "$probe_root"
mkdir -- "$run_root"
cat /proc/self/cgroup > "$run_root/batch_cgroup.txt"
awk '$3 == "cgroup" || $3 == "cgroup2"' /proc/mounts > "$run_root/cgroup_mounts.txt"

setsid sleep 8 &
target_pid=$!
identity=
for _ in 1 2 3 4 5 6 7 8 9 10; do
  identity=$(ps -o pid= -o pgid= -o sid= -p "$target_pid" 2>/dev/null | xargs || true)
  [[ -n "$identity" ]] && break
  sleep 0.1
done
[[ -n "$identity" ]] || { echo "setsid probe child unavailable" >&2; exit 3; }
cat "/proc/$target_pid/cgroup" > "$run_root/target_cgroup.txt"
read -r observed_pid observed_pgid observed_sid <<< "$identity"
[[ "$observed_pid" == "$target_pid" && "$observed_pgid" == "$target_pid" && \
   "$observed_sid" == "$target_pid" ]] || {
  kill -TERM "$target_pid" 2>/dev/null || true
  wait "$target_pid" 2>/dev/null || true
  echo "setsid probe identity mismatch" >&2
  exit 3
}
printf 'pid\tpgid\tsid\thost\n%s\t%s\t%s\t%s\n' \
  "$observed_pid" "$observed_pgid" "$observed_sid" "$(hostname -s)" \
  > "$run_root/process_group_identity.tsv"

ready="$run_root/cgroup_guard.ready"
bash "$guard" --pid="$target_pid" --pgid="$observed_pgid" \
  --log="$run_root/cgroup_memory.tsv" --ready="$ready" --interval=1 &
guard_pid=$!
for _ in 1 2 3 4 5 6 7 8 9 10; do
  [[ -f "$ready" ]] && break
  kill -0 "$guard_pid" 2>/dev/null || break
  sleep 0.2
done
if [[ ! -f "$ready" ]]; then
  kill -TERM -- "-$observed_pgid" 2>/dev/null || true
  wait "$target_pid" 2>/dev/null || true
  wait "$guard_pid" 2>/dev/null || true
  echo "cgroup probe guard did not become ready" >&2
  exit 3
fi

wait "$target_pid"
wait "$guard_pid"
awk -F'\t' 'NR>1 {seen=1} END {exit !seen}' "$run_root/cgroup_memory.tsv"
grep -F $'\tPASS\tcontinue\t' "$run_root/cgroup_memory.tsv" >/dev/null
printf 'dqcp-n10-heavy-runtime-memory-benchmark/20260906-v1\n' > "$run_root/PROBE_PASS"
