#!/usr/bin/env bash
#SBATCH --job-name=dqcp-n10-v4-basis
#SBATCH --partition=7day
#SBATCH --constraint=amd
#SBATCH --nodelist=example-node-384-0
#SBATCH --exclude=example-node-384-4
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=48
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --mem=350G
#SBATCH --exclusive
#SBATCH --time=2-00:00:00
#SBATCH --no-requeue
#SBATCH --chdir=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/controls/n10_heavy_basis_benchmark_20260906_v4/logs
#SBATCH --output=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/controls/n10_heavy_basis_benchmark_20260906_v4/logs/basis-%j.out
#SBATCH --error=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/controls/n10_heavy_basis_benchmark_20260906_v4/logs/basis-%j.err

set -euo pipefail
umask 077
export PATH=/usr/bin:/bin

schema=dqcp-n10-heavy-basis-benchmark/20260906-v4
package=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/benchmarks/n10_heavy_basis_benchmark_20260906_v4
results=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/results/n10_heavy_basis_benchmark_20260906_v4
control=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/controls/n10_heavy_basis_benchmark_20260906_v4
project=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/project
julia=/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/runtime/julia-1.10.12/bin/julia
depot=/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot
package_receipt="$control/PACKAGE_MANIFEST.receipt"
guard_limit_bytes=354334801920

[[ "$(hostname -s)" == example-node-384-0 && "${SLURM_CPUS_PER_TASK:?}" == 48 ]] || exit 2
[[ "$(lscpu | awk -F: '/Vendor ID/ {gsub(/ /, "", $2); print $2}')" == AuthenticAMD ]] || exit 2
bash "$package/verify_package_20260906_v4.sh" "$package_receipt" >/dev/null
mkdir -p -m 700 "$results/runs"
[[ "$(realpath -e -- "$results")" == "$results" && "$(realpath -e -- "$control")" == "$control" ]] || exit 2
run="$results/runs/${SLURM_JOB_ID:?}"
[[ ! -e "$run" && ! -L "$run" ]] || exit 2
mkdir -m 700 "$run"
bash "$package/verify_fixed_inputs_20260906_v4.sh" "$run/fixed_inputs.tsv"

launch_guarded_build() {
  local tag=$1
  local outdir="$run/$tag"
  local pid_file="$run/$tag.pid"
  local pgid_file="$run/$tag.pgid"
  local cgroup_file="$run/$tag.cgroup"
  local barrier="$run/$tag.barrier"
  local ready="$run/$tag.guard.ready"
  local log="$run/$tag.cgroup.tsv"
  local affinity="$run/$tag.affinity.tsv"
  mkdir -m 700 "$outdir"

  srun --nodes=1 --ntasks=1 --cpus-per-task=48 --exact --exclusive \
    --threads-per-core=1 --cpu-bind=cores --mem-bind=local --kill-on-bad-exit=1 \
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
      { grep -E "^(Cpus_allowed_list|Mems_allowed_list):" /proc/self/status; numactl --show 2>&1 || true; } > "$4"
      while [[ ! -f "$5" ]]; do sleep .1; done
      exec env -i PATH=/usr/bin:/bin HOME=/nonexistent JULIA_DEPOT_PATH="$6" JULIA_PKG_PRECOMPILE_AUTO=0 JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 OMP_NUM_THREADS=48 OMP_PLACES=cores OMP_PROC_BIND=spread OMP_MAX_ACTIVE_LEVELS=1 DQCP_V4_CGROUP="$(<"$3")" \
        "$7" --threads=1 --startup-file=no --compiled-modules=no --project="$8" "$9" --task=3 --outdir="${10}"
    ' bash "$pid_file" "$pgid_file" "$cgroup_file" "$affinity" "$barrier" "$depot" "$julia" "$project" "$package/basis_worker_20260906_v4.jl" "$outdir" &
  local launcher=$!

  for _ in {1..100}; do
    [[ -s "$pid_file" && -s "$pgid_file" && -s "$cgroup_file" ]] && break
    kill -0 "$launcher" 2>/dev/null || return 3
    sleep .1
  done
  [[ -s "$pid_file" && -s "$pgid_file" && -s "$cgroup_file" ]] || return 3
  local payload_pid payload_pgid payload_cgroup
  payload_pid=$(<"$pid_file")
  payload_pgid=$(<"$pgid_file")
  payload_cgroup=$(<"$cgroup_file")
  [[ "$payload_pid" == "$payload_pgid" ]] || return 3
  bash "$package/cgroup_guard_20260906_v4.sh" \
    --pid="$payload_pid" --pgid="$payload_pgid" --cgroup="$payload_cgroup" \
    --ready="$ready" --log="$log" --limit-bytes="$guard_limit_bytes" &
  local guard=$!
  for _ in {1..100}; do
    [[ -s "$ready" ]] && break
    kill -0 "$guard" 2>/dev/null || return 3
    sleep .1
  done
  [[ -s "$ready" && "$(<"$ready")" == "$payload_cgroup" ]] || return 3
  touch "$barrier"

  while kill -0 "$launcher" 2>/dev/null && kill -0 "$guard" 2>/dev/null; do
    sleep 1
  done
  if kill -0 "$launcher" 2>/dev/null && ! kill -0 "$guard" 2>/dev/null; then
    kill -TERM -- "-$payload_pgid" 2>/dev/null || true
    sleep 1
    kill -KILL -- "-$payload_pgid" 2>/dev/null || true
  fi
  set +e
  wait "$launcher"
  local launcher_rc=$?
  wait "$guard"
  local guard_rc=$?
  set -e
  [[ "$launcher_rc" == 0 && "$guard_rc" == 0 ]] || return 4
  [[ -f "$outdir/WORKER_COMPLETE" && -f "$outdir/basis_fingerprint.tsv" && -f "$outdir/runtime_metadata.tsv" ]] || return 5

  local peak swap oom oom_kill oom_group_kill samples
  peak=$(awk -F'\t' 'NR > 1 && $2 + 0 > maximum {maximum=$2+0} END {printf "%.0f", maximum+0}' "$log")
  swap=$(awk -F'\t' 'NR > 1 && $3 + 0 > maximum {maximum=$3+0} END {printf "%.0f", maximum+0}' "$log")
  oom=$(awk -F'\t' 'NR > 1 && $4 + 0 > maximum {maximum=$4+0} END {printf "%.0f", maximum+0}' "$log")
  oom_kill=$(awk -F'\t' 'NR > 1 && $5 + 0 > maximum {maximum=$5+0} END {printf "%.0f", maximum+0}' "$log")
  oom_group_kill=$(awk -F'\t' 'NR > 1 && $6 + 0 > maximum {maximum=$6+0} END {printf "%.0f", maximum+0}' "$log")
  samples=$(awk 'END {print NR-1}' "$log")
  [[ "$samples" =~ ^[1-9][0-9]*$ ]] || return 6
  (( peak <= guard_limit_bytes && swap == 0 && oom == 0 && oom_kill == 0 && oom_group_kill == 0 )) || return 6
  printf 'samples\t%s\npeak_bytes\t%s\nswap_current_bytes\t%s\noom\t%s\noom_kill\t%s\noom_group_kill\t%s\ncgroup\t%s\n' \
    "$samples" "$peak" "$swap" "$oom" "$oom_kill" "$oom_group_kill" "$payload_cgroup" > "$run/$tag.cgroup_summary.tsv"
}

launch_guarded_build build1
launch_guarded_build build2
cmp -s "$run/build1/basis_fingerprint.tsv" "$run/build2/basis_fingerprint.tsv" || exit 7

package_manifest_sha=$(awk '$1=="package_manifest_sha256" {print $2}' <(bash "$package/verify_package_20260906_v4.sh" "$package_receipt"))
fixed_inputs_sha=$(sha256sum -- "$run/fixed_inputs.tsv" | awk '{print $1}')
fingerprint_sha=$(sha256sum -- "$run/build1/basis_fingerprint.tsv" | awk '{print $1}')
payload_manifest="$run/payload.sha256"
temporary_manifest="$run/payload.sha256.tmp"
(
  cd -- "$run"
  find . -type f ! -name payload.sha256 ! -name payload.sha256.tmp ! -name BENCHMARK_COMPLETE ! -name BENCHMARK_COMPLETE.tmp -printf '%P\n' | LC_ALL=C sort |
    while IFS= read -r file; do sha256sum -- "$file"; done
) > "$temporary_manifest"
mv -- "$temporary_manifest" "$payload_manifest"
payload_manifest_sha=$(sha256sum -- "$payload_manifest" | awk '{print $1}')
{
  printf 'schema=%s\n' "$schema"
  printf 'status=BENCHMARK_DIAGNOSTIC_COMPLETE\n'
  printf 'slurm_job_id=%s\n' "$SLURM_JOB_ID"
  printf 'node=%s\n' "$(hostname -s)"
  printf 'package_manifest_sha256=%s\n' "$package_manifest_sha"
  printf 'fixed_inputs_sha256=%s\n' "$fixed_inputs_sha"
  printf 'basis_fingerprint_sha256=%s\n' "$fingerprint_sha"
  printf 'payload_manifest_sha256=%s\n' "$payload_manifest_sha"
} > "$run/BENCHMARK_COMPLETE.tmp"
mv -- "$run/BENCHMARK_COMPLETE.tmp" "$run/BENCHMARK_COMPLETE"
