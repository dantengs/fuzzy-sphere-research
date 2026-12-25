#!/usr/bin/env bash
set -euo pipefail
umask 077
export PATH=/usr/bin:/bin

mode=test-only
ack=
probe_job=
for argument in "$@"; do
  case "$argument" in
    --mode=*) mode=${argument#*=} ;;
    --ack=*) ack=${argument#*=} ;;
    --probe-job=*) probe_job=${argument#*=} ;;
    *) exit 2 ;;
  esac
done
[[ "$mode" == test-only || "$mode" == submit-probe || "$mode" == submit-basis ]] || exit 2

schema=dqcp-n10-heavy-basis-benchmark/20260906-v6
package=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/benchmarks/n10_heavy_basis_benchmark_20260906_v6
results=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/results/n10_heavy_basis_benchmark_20260906_v6
control=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/controls/n10_heavy_basis_benchmark_20260906_v6
package_receipt="$control/PACKAGE_MANIFEST.receipt"
node=example-node-384-0

bash "$package/verify_package_20260906_v6.sh" "$package_receipt" >/dev/null
temporary_dir=$(mktemp -d /tmp/dqcp-v6-preflight.XXXXXX)
temporary="$temporary_dir/fixed_inputs.tsv"
trap 'rm -f -- "$temporary"; rmdir -- "$temporary_dir"' EXIT
bash "$package/verify_fixed_inputs_20260906_v6.sh" "$temporary"
rm -f -- "$temporary"
rmdir -- "$temporary_dir"
trap - EXIT
printf 'preflight=PASS mode=%s node=%s\n' "$mode" "$node"
[[ "$mode" == test-only ]] && exit 0
[[ "$ack" == I_APPROVE_DQCP_N10_HEAVY_BASIS_V6 ]] || { echo "exact acknowledgement required" >&2; exit 2; }
mkdir -p -m 700 "$control/logs"
[[ "$(realpath -e -- "$control/logs")" == "$control/logs" ]] || exit 2

node_states=$(sinfo -N -n "$node" -h -o '%t' | LC_ALL=C sort -u)
[[ "$node_states" == idle ]] || { echo "fixed pilot node is not idle" >&2; exit 2; }

if [[ "$mode" == submit-probe ]]; then
  job=$(sbatch --parsable --export=NONE --nodelist="$node" --chdir="$control/logs" \
    --output="$control/logs/probe-%j.out" --error="$control/logs/probe-%j.err" \
    "$package/slurm_cpu1g_probe_20260906_v6.sh")
  job=${job%%;*}
  [[ "$job" =~ ^[0-9]+$ ]] || exit 2
  printf 'probe_job=%s\nprobe_receipt=%s/probes/%s/PROBE_PASS.receipt\n' "$job" "$control" "$job"
  exit 0
fi

[[ "$probe_job" =~ ^[0-9]+$ ]] || exit 2
receipt="$control/probes/$probe_job/PROBE_PASS.receipt"
[[ -f "$receipt" && ! -L "$receipt" && "$(realpath -e -- "$receipt")" == "$receipt" ]] || exit 2
[[ "$(grep -Fxc "schema=$schema" "$receipt")" == 1 ]]
[[ "$(grep -Fxc status=PASS "$receipt")" == 1 ]]
[[ "$(grep -Fxc "slurm_job_id=$probe_job" "$receipt")" == 1 ]]
[[ "$(grep -Fxc "node=$node" "$receipt")" == 1 ]]
package_manifest_sha=$(sha256sum -- "$package/PACKAGE_MANIFEST.sha256" | awk '{print $1}')
[[ "$(grep -Fxc "package_manifest_sha256=$package_manifest_sha" "$receipt")" == 1 ]]
probe_fixed="$results/probes/$probe_job/fixed_inputs.tsv"
[[ -f "$probe_fixed" && ! -L "$probe_fixed" ]]
probe_fixed_sha=$(sha256sum -- "$probe_fixed" | awk '{print $1}')
[[ "$(grep -Fxc "fixed_inputs_sha256=$probe_fixed_sha" "$receipt")" == 1 ]]
probe_log="$results/probes/$probe_job/cgroup.tsv"
probe_self_test="$results/probes/$probe_job/worker_self_test.txt"
probe_kill_marker="$results/probes/$probe_job/PROBE_KILL_PROPAGATION_PASS"
[[ -f "$probe_log" && ! -L "$probe_log" && -f "$probe_self_test" && ! -L "$probe_self_test" && -f "$probe_kill_marker" && ! -L "$probe_kill_marker" ]]
grep -qx "$schema" "$probe_kill_marker"
grep -qx 'active_coordinate_self_test=PASS' "$probe_self_test"
probe_log_sha=$(sha256sum -- "$probe_log" | awk '{print $1}')
probe_self_test_sha=$(sha256sum -- "$probe_self_test" | awk '{print $1}')
probe_kill_marker_sha=$(sha256sum -- "$probe_kill_marker" | awk '{print $1}')
[[ "$(grep -Fxc "cgroup_log_sha256=$probe_log_sha" "$receipt")" == 1 ]]
[[ "$(grep -Fxc "worker_self_test_sha256=$probe_self_test_sha" "$receipt")" == 1 ]]
[[ "$(grep -Fxc "kill_marker_sha256=$probe_kill_marker_sha" "$receipt")" == 1 ]]

record=$(scontrol show job -o "$probe_job")
grep -qw "JobId=$probe_job" <<< "$record"
grep -qw 'JobState=COMPLETED' <<< "$record"
grep -qw 'ExitCode=0:0' <<< "$record"
grep -qw "NodeList=$node" <<< "$record"

job=$(sbatch --parsable --export=NONE --nodelist="$node" --chdir="$control/logs" \
  --output="$control/logs/basis-%j.out" --error="$control/logs/basis-%j.err" \
  "$package/slurm_single48_basis_20260906_v6.sh")
job=${job%%;*}
[[ "$job" =~ ^[0-9]+$ ]] || exit 2
printf 'basis_job=%s\nvalidated_probe_job=%s\n' "$job" "$probe_job"
