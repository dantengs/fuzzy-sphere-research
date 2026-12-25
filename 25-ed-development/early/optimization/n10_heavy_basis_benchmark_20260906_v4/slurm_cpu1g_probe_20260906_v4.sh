#!/usr/bin/env bash
#SBATCH --job-name=dqcp-n10-v4-probe
#SBATCH --partition=short
#SBATCH --constraint=amd
#SBATCH --nodelist=example-node-384-0
#SBATCH --exclude=example-node-384-4
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --chdir=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/controls/n10_heavy_basis_benchmark_20260906_v4/logs
#SBATCH --output=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/controls/n10_heavy_basis_benchmark_20260906_v4/logs/probe-%j.out
#SBATCH --error=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/controls/n10_heavy_basis_benchmark_20260906_v4/logs/probe-%j.err

set -euo pipefail
umask 077
export PATH=/usr/bin:/bin

schema=dqcp-n10-heavy-basis-benchmark/20260906-v4
package=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/benchmarks/n10_heavy_basis_benchmark_20260906_v4
results=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/results/n10_heavy_basis_benchmark_20260906_v4
control=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/controls/n10_heavy_basis_benchmark_20260906_v4
package_receipt="$control/PACKAGE_MANIFEST.receipt"

[[ "$(hostname -s)" == example-node-384-0 ]] || exit 2
[[ "$(lscpu | awk -F: '/Vendor ID/ {gsub(/ /, "", $2); print $2}')" == AuthenticAMD ]] || exit 2
bash "$package/verify_package_20260906_v4.sh" "$package_receipt" >/dev/null

mkdir -p -m 700 "$results/probes" "$control/probes"
[[ "$(realpath -e -- "$results")" == "$results" && "$(realpath -e -- "$control")" == "$control" ]] || exit 2
run="$results/probes/${SLURM_JOB_ID:?}"
receipt_dir="$control/probes/$SLURM_JOB_ID"
[[ ! -e "$run" && ! -L "$run" && ! -e "$receipt_dir" && ! -L "$receipt_dir" ]] || exit 2
mkdir -m 700 "$run" "$receipt_dir"
bash "$package/verify_fixed_inputs_20260906_v4.sh" "$run/fixed_inputs.tsv"
env -i PATH=/usr/bin:/bin HOME=/nonexistent JULIA_DEPOT_PATH=/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot JULIA_PKG_PRECOMPILE_AUTO=0 JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 \
  /nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/runtime/julia-1.10.12/bin/julia \
  --threads=1 --startup-file=no --compiled-modules=no \
  --project=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/project \
  -e 'include(ARGS[1]); active_coordinate_self_test()' "$package/basis_worker_20260906_v4.jl" \
  > "$run/worker_self_test.txt"
grep -qx 'active_coordinate_self_test=PASS' "$run/worker_self_test.txt"

pid_file="$run/payload.pid"
pgid_file="$run/payload.pgid"
cgroup_file="$run/payload.cgroup"
barrier="$run/payload.barrier"
ready="$run/guard.ready"
log="$run/cgroup.tsv"

srun --nodes=1 --ntasks=1 --cpus-per-task=1 --exact --exclusive --cpu-bind=cores --kill-on-bad-exit=1 \
  setsid bash -c '
    set -euo pipefail
    umask 077
    printf "%s\n" "$$" > "$1"
    ps -o pgid= -p "$$" | tr -d " " > "$2"
    relative=$(awk -F:: '\''$1=="0" {print $2; exit}'\'' /proc/self/cgroup)
    [[ -n "$relative" && "$relative" != / ]] || exit 97
    cgroup=/sys/fs/cgroup/${relative#/}
    [[ -d "$cgroup" && "$cgroup" != /sys/fs/cgroup ]] || exit 97
    realpath -e -- "$cgroup" > "$3"
    while [[ ! -f "$4" ]]; do sleep .1; done
    exec sleep 60
  ' bash "$pid_file" "$pgid_file" "$cgroup_file" "$barrier" &
launcher=$!

for _ in {1..100}; do
  [[ -s "$pid_file" && -s "$pgid_file" && -s "$cgroup_file" ]] && break
  kill -0 "$launcher" 2>/dev/null || exit 3
  sleep .1
done
[[ -s "$pid_file" && -s "$pgid_file" && -s "$cgroup_file" ]] || exit 3
payload_pid=$(<"$pid_file")
payload_pgid=$(<"$pgid_file")
payload_cgroup=$(<"$cgroup_file")
[[ "$payload_pid" == "$payload_pgid" ]] || exit 3

bash "$package/cgroup_guard_20260906_v4.sh" \
  --pid="$payload_pid" --pgid="$payload_pgid" --cgroup="$payload_cgroup" \
  --ready="$ready" --log="$log" --limit-bytes=1 &
guard=$!
for _ in {1..100}; do
  [[ -s "$ready" ]] && break
  kill -0 "$guard" 2>/dev/null || exit 3
  sleep .1
done
[[ -s "$ready" && "$(<"$ready")" == "$payload_cgroup" ]] || exit 3
touch "$barrier"

set +e
wait "$launcher"
launcher_rc=$?
wait "$guard"
guard_rc=$?
set -e
[[ "$launcher_rc" != 0 && "$guard_rc" == 42 ]] || exit 4
printf '%s\n' "$schema" > "$run/PROBE_KILL_PROPAGATION_PASS"

package_manifest_sha=$(awk '$1=="package_manifest_sha256" {print $2}' <(bash "$package/verify_package_20260906_v4.sh" "$package_receipt"))
fixed_inputs_sha=$(sha256sum -- "$run/fixed_inputs.tsv" | awk '{print $1}')
cgroup_sha=$(sha256sum -- "$log" | awk '{print $1}')
self_test_sha=$(sha256sum -- "$run/worker_self_test.txt" | awk '{print $1}')
kill_marker_sha=$(sha256sum -- "$run/PROBE_KILL_PROPAGATION_PASS" | awk '{print $1}')
temporary="$receipt_dir/PROBE_PASS.receipt.tmp"
{
  printf 'schema=%s\n' "$schema"
  printf 'status=PASS\n'
  printf 'slurm_job_id=%s\n' "$SLURM_JOB_ID"
  printf 'node=%s\n' "$(hostname -s)"
  printf 'package_manifest_sha256=%s\n' "$package_manifest_sha"
  printf 'fixed_inputs_sha256=%s\n' "$fixed_inputs_sha"
  printf 'cgroup_log_sha256=%s\n' "$cgroup_sha"
  printf 'worker_self_test_sha256=%s\n' "$self_test_sha"
  printf 'kill_marker_sha256=%s\n' "$kill_marker_sha"
} > "$temporary"
mv -- "$temporary" "$receipt_dir/PROBE_PASS.receipt"
