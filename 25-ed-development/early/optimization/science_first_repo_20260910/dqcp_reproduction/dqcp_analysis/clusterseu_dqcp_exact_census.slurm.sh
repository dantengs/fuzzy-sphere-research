#!/usr/bin/env bash
#SBATCH --partition=short
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --exclude=example-node-384-4
#SBATCH --open-mode=append
#SBATCH --no-requeue

set -euo pipefail
umask 077

process_is_running() {
  local state
  state="$(ps -o stat= -p "$1" 2>/dev/null | tr -d ' ')"
  test -n "${state}" && test "${state#Z}" = "${state}"
}

: "${DQCP_NM:?DQCP_NM is required}"
: "${DQCP_WORKERS:?DQCP_WORKERS is required}"
: "${DQCP_OUTDIR:?DQCP_OUTDIR is required}"
: "${DQCP_RUN_ROLE:?DQCP_RUN_ROLE is required}"
: "${DQCP_GIT_REVISION:?DQCP_GIT_REVISION is required}"

package_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)"
reference="${package_dir}/dqcp_exact_census_reference_v1.json"
counter="${package_dir}/dqcp_exact_census.py"
validator="${package_dir}/validate_dqcp_exact_census.py"
monitor="${package_dir}/dqcp_resource_monitor.py"
manifest="${package_dir}/PACKAGE.sha256"

test -f "${manifest}"
(cd "${package_dir}" && sha256sum -c PACKAGE.sha256)
test "$(hostname -s)" != "example-node-384-4"
test ! -e "${DQCP_OUTDIR}"
test "${DQCP_WORKERS}" -ge 1
test "${DQCP_WORKERS}" -le "${SLURM_CPUS_PER_TASK:?missing SLURM_CPUS_PER_TASK}"

export PYTHONHASHSEED=0
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
export LC_ALL=C.UTF-8

launch_meta="${DQCP_OUTDIR}.launch.json"
telemetry="${DQCP_OUTDIR}.resource.tsv"
resource_summary="${DQCP_OUTDIR}.resource_summary.json"
resource_context="${DQCP_OUTDIR}.resource_context.txt"
monitor_ready="${DQCP_OUTDIR}.monitor.ready"
barrier="${DQCP_OUTDIR}.barrier"
external_manifest="${DQCP_OUTDIR}.external.sha256"
for external in "${launch_meta}" "${telemetry}" "${resource_summary}" "${resource_context}" "${monitor_ready}" "${barrier}" "${external_manifest}"; do
  test ! -e "${external}"
done

python3 -B - <<'PY' > "${launch_meta}"
import datetime
import json
import os
import platform
import socket
print(json.dumps({
    "job_id": os.environ.get("SLURM_JOB_ID", ""),
    "job_name": os.environ.get("SLURM_JOB_NAME", ""),
    "nm": int(os.environ["DQCP_NM"]),
    "workers": int(os.environ["DQCP_WORKERS"]),
    "role": os.environ["DQCP_RUN_ROLE"],
    "git_revision": os.environ["DQCP_GIT_REVISION"],
    "hostname": socket.gethostname(),
    "platform": platform.platform(),
    "cpus_per_task": int(os.environ["SLURM_CPUS_PER_TASK"]),
    "mem_per_node_mib": int(os.environ.get("SLURM_MEM_PER_NODE", "0")),
    "started_at_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
}, indent=2, sort_keys=True))
PY

{
  printf 'hostname\t%s\n' "$(hostname -f)"
  printf 'allowed_cpus\t%s\n' "$(awk '/Cpus_allowed_list/ {print $2}' /proc/self/status)"
  printf 'allowed_mems\t%s\n' "$(awk '/Mems_allowed_list/ {print $2}' /proc/self/status)"
  lscpu
} > "${resource_context}"

relative_cgroup="$(awk -F:: '$1=="0" {print $2; exit}' /proc/self/cgroup)"
test -n "${relative_cgroup}"
test "${relative_cgroup}" != "/"
cgroup="/sys/fs/cgroup/${relative_cgroup#/}"
test -f "${cgroup}/cpu.stat"

setsid bash -c '
  barrier="$1"; shift
  while test ! -e "${barrier}"; do sleep 0.02; done
  exec "$@"
' bash "${barrier}" python3 -B "${counter}" \
  --nm="${DQCP_NM}" \
  --workers="${DQCP_WORKERS}" \
  --reference="${reference}" \
  --source="${validator}" \
  --source="${monitor}" \
  --source="${BASH_SOURCE[0]}" \
  --source="${manifest}" \
  --outdir="${DQCP_OUTDIR}" &
counter_pid=$!
counter_pgid="$(ps -o pgid= -p "${counter_pid}" | tr -d ' ')"

python3 -B "${monitor}" \
  --pid="${counter_pid}" \
  --pgid="${counter_pgid}" \
  --cgroup="${cgroup}" \
  --allocated-cpus="${SLURM_CPUS_PER_TASK}" \
  --guard-bytes="$((16 * 1024 * 1024 * 1024))" \
  --interval=0.2 \
  --telemetry="${telemetry}" \
  --summary="${resource_summary}" \
  --ready="${monitor_ready}" &
monitor_pid=$!

for _ in $(seq 1 250); do
  test -e "${monitor_ready}" && break
  if ! process_is_running "${monitor_pid}"; then
    kill -TERM -- "-${counter_pgid}" 2>/dev/null || true
    wait "${monitor_pid}" || true
    wait "${counter_pid}" || true
    echo 'resource monitor failed before ready' >&2
    exit 96
  fi
  sleep 0.02
done
test -e "${monitor_ready}"
: > "${barrier}"

set +e
while process_is_running "${counter_pid}"; do
  if ! process_is_running "${monitor_pid}"; then
    kill -TERM -- "-${counter_pgid}" 2>/dev/null || true
    wait "${counter_pid}"
    counter_rc=$?
    wait "${monitor_pid}"
    monitor_rc=$?
    set -e
    echo "resource monitor died while payload was active rc=${monitor_rc}" >&2
    exit 95
  fi
  sleep 0.2
done
wait "${counter_pid}"
counter_rc=$?
wait "${monitor_pid}"
monitor_rc=$?
set -e
test "${counter_rc}" -eq 0
test "${monitor_rc}" -eq 0

python3 -B "${validator}" --result="${DQCP_OUTDIR}" --nm="${DQCP_NM}"
sha256sum "${launch_meta}" "${telemetry}" "${resource_summary}" "${resource_context}" "${DQCP_OUTDIR}/artifact_manifest.json" > "${external_manifest}"
python3 -B - "${DQCP_OUTDIR}/summary.json" "${resource_summary}" <<'PY'
import json
import sys
counter = json.load(open(sys.argv[1], encoding="utf-8"))
resource = json.load(open(sys.argv[2], encoding="utf-8"))
print(json.dumps({
    "status": "DQCP_CENSUS_PASS",
    "nm": counter["nm"],
    "workers": counter["workers"],
    "counter_elapsed_seconds": counter["elapsed_seconds"],
    "monitor_wall_seconds": resource["wall_seconds"],
    "average_used_cores": resource["average_used_cores"],
    "allocation_cpu_utilization_percent": resource["average_allocation_cpu_utilization_percent"],
    "peak_cgroup_memory_bytes": resource["peak_cgroup_memory_reported_bytes"],
}, sort_keys=True))
PY
