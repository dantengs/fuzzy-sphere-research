#!/usr/bin/env bash
#SBATCH --job-name=dqcp-n10-runtime-probe-v2
#SBATCH --partition=short
#SBATCH --constraint=amd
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
[[ "${script_dir##*/}" == n10_heavy_runtime_memory_20260906_v2 ]] || {
  echo "invalid benchmark script directory: $script_dir" >&2; exit 2;
}
guard="$script_dir/cgroup_guard_20260906_v2.sh"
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
[[ "$(hostname -s)" =~ ^example-node-384-[0-3]$ ]] || {
  echo "runtime probe requires one of example-node-384-0 through example-node-384-3" >&2; exit 2;
}

julia_bin=${DQCP_BENCH_JULIA:-/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/runtime/julia-1.10.12/bin/julia}
analysis_dir=$(cd -- "$script_dir/../.." && pwd -P)
project_dir=$(cd -- "$analysis_dir/.." && pwd -P)
export JULIA_DEPOT_PATH=/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot
export JULIA_PKG_PRECOMPILE_AUTO=0

runtime_preflight() {
  "$julia_bin" --startup-file=no --compiled-modules=no "--project=$project_dir" -e \
    'using FuzzifiED; VERSION == v"1.10.12" || error("Julia VERSION mismatch: $(VERSION)"); Base.pkgversion(FuzzifiED) == v"1.3.0" || error("FuzzifiED version mismatch: $(Base.pkgversion(FuzzifiED))"); println("runtime=PASS"); println("julia_version=", VERSION); println("fuzzified_version=", Base.pkgversion(FuzzifiED)); println("JULIA_DEPOT_PATH=", ENV["JULIA_DEPOT_PATH"]); println("JULIA_PKG_PRECOMPILE_AUTO=", ENV["JULIA_PKG_PRECOMPILE_AUTO"])'
}

run_root="$probe_root/${SLURM_JOB_ID:?}"
[[ ! -e "$run_root" && ! -L "$run_root" ]] || {
  echo "refuse existing probe root" >&2; exit 2;
}
mkdir -p -- "$probe_root"
mkdir -- "$run_root"
start_seconds=$SECONDS
hostname -f > "$run_root/host.txt"
{
  printf 'schema=dqcp-n10-heavy-runtime-memory-benchmark/20260906-v2\n'
  printf 'JULIA_DEPOT_PATH=%s\n' "$JULIA_DEPOT_PATH"
  printf 'JULIA_PKG_PRECOMPILE_AUTO=%s\n' "$JULIA_PKG_PRECOMPILE_AUTO"
  printf 'SLURM_JOB_ID=%s\n' "${SLURM_JOB_ID:-}"
} > "$run_root/environment.txt"
runtime_preflight > "$run_root/runtime_preflight.txt"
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

target_rc=0; wait "$target_pid" || target_rc=$?
guard_rc=0; wait "$guard_pid" || guard_rc=$?
printf 'target_exit=%s\nguard_exit=%s\n' "$target_rc" "$guard_rc" > "$run_root/exit_status.txt"
printf '%s\n' "$((SECONDS - start_seconds))" > "$run_root/elapsed_seconds.txt"
(( target_rc == 0 && guard_rc == 0 )) || {
  echo "runtime probe child or guard failed" >&2; exit 1;
}
awk -F'\t' 'NR>1 {seen=1} END {exit !seen}' "$run_root/cgroup_memory.tsv"
grep -F $'\tPASS\tcontinue\t' "$run_root/cgroup_memory.tsv" >/dev/null
peak_bytes=$(awk -F'\t' 'NR>1 && $5+0>m {m=$5+0} END {printf "%.0f",m}' "$run_root/cgroup_memory.tsv")
[[ -n "$peak_bytes" ]] || { echo "probe peak telemetry missing" >&2; exit 1; }
printf '%s\n' "$peak_bytes" > "$run_root/peak_bytes.txt"
printf 'dqcp-n10-heavy-runtime-memory-benchmark/20260906-v2\n' > "$run_root/PROBE_PASS"
