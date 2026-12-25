#!/usr/bin/env bash
# Array tasks are grouped by endpoint sector pair in external_ope_tasks.tsv.
# Start N9/N10 with %1.  Change the throttle only after a successful pilot
# documents cache traffic, VmHWM and cgroup peak with the same adapter.
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --array=0-0%1
#SBATCH --exclude=example-node-384-4
#SBATCH --open-mode=append
#SBATCH --no-requeue

set -euo pipefail
umask 077
: "${DQCP_CONTROL_ROOT:?immutable control root required}"
: "${DQCP_TASK_TABLE:?task table required}"
: "${DQCP_ARRAY_ROOT:?new array output parent required}"
: "${DQCP_ADAPTER:?site-specific adapter required}"
: "${SLURM_ARRAY_TASK_ID:?array index required}"
: "${DQCP_RUNTIME_PROJECT_ROOT:?audited Julia environment required}" "${DQCP_SOURCE_ROOT:?immutable deployed source required}" "${DQCP_PROJECT_TOML_SHA256:?}" "${DQCP_PROJECT_MANIFEST_SHA256:?}" "${DQCP_KPROJ_SOURCE_SHA256:?}"

line=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" "$DQCP_TASK_TABLE")
IFS=$'\t' read -r task_id manifest_path <<< "$line"
test -n "$task_id" && test -n "$manifest_path"
output_root="$DQCP_ARRAY_ROOT/$task_id"
test ! -e "$output_root"
test ! -e "${output_root}.time-v"; test ! -e "${output_root}.telemetry-start"; test ! -e "${output_root}.telemetry-end"
set -o noclobber
test "$(hostname -s)" != "example-node-384-4"
source /etc/profile.d/modules.sh
module purge
module load julia/1.11.7 python/3.13.15
test "$(sha256sum "$DQCP_RUNTIME_PROJECT_ROOT/Project.toml" | awk '{print $1}')" = "$DQCP_PROJECT_TOML_SHA256"
test "$(sha256sum "$DQCP_RUNTIME_PROJECT_ROOT/Manifest.toml" | awk '{print $1}')" = "$DQCP_PROJECT_MANIFEST_SHA256"
test "$(sha256sum "$DQCP_SOURCE_ROOT/dqcp_k_projection/dqcp_k_projection.jl" | awk '{print $1}')" = "$DQCP_KPROJ_SOURCE_SHA256"
export JULIA_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 LC_ALL=C.UTF-8
export DQCP_SOURCE_ROOT
cgroup_root="/sys/fs/cgroup$(awk -F: '$1=="0" {print $3}' /proc/self/cgroup)"
for metric in memory.current memory.peak memory.swap.current memory.swap.peak memory.events; do test -r "$cgroup_root/$metric"; done
cgroup_value(){ cat "$cgroup_root/$1"; }
cgroup_events(){ tr '\n' ';' < "$cgroup_root/memory.events"; }
python3 -B "$DQCP_CONTROL_ROOT/validate_external_ope_manifest.py" "$manifest_path" --check-files --expected-result-root "$output_root"
{
  date --iso-8601=seconds
  echo "node=$(hostname -s)"
  echo "cpus=${SLURM_CPUS_PER_TASK}"
  echo "threads=${JULIA_NUM_THREADS}"
  echo "affinity=$(taskset -pc $$)"
  echo "cgroup.root=${cgroup_root}"
  echo "memory.current=$(cgroup_value memory.current)"
  echo "memory.peak=$(cgroup_value memory.peak)"
  echo "memory.swap.current=$(cgroup_value memory.swap.current)"
  echo "memory.swap.peak=$(cgroup_value memory.swap.peak)"
  echo "memory.events=$(cgroup_events)"
} > "${output_root}.telemetry-start"
scientific_root="${output_root}.scientific.${SLURM_JOB_ID}_${SLURM_ARRAY_TASK_ID}"
set +e
python3 -B "$DQCP_CONTROL_ROOT/run_with_resource_telemetry.py" --output "${output_root}.time-v" -- julia --compiled-modules=no --project="$DQCP_RUNTIME_PROJECT_ROOT" "$DQCP_CONTROL_ROOT/external_ope_cache_worker.jl" \
  --adapter "$DQCP_ADAPTER" --task-manifest "$manifest_path" --staging-root "$scientific_root" --output-root "$output_root"
worker_status=$?
set -e
{
  date --iso-8601=seconds
  echo "memory.current=$(cgroup_value memory.current)"
  echo "memory.peak=$(cgroup_value memory.peak)"
  echo "memory.swap.current=$(cgroup_value memory.swap.current)"
  echo "memory.swap.peak=$(cgroup_value memory.swap.peak)"
  echo "memory.events=$(cgroup_events)"
} > "${output_root}.telemetry-end"
test "$worker_status" -eq 0
python3 -B "$DQCP_CONTROL_ROOT/finalize_external_ope_shard.py" --scientific-root "$scientific_root" \
  --output-root "$output_root" --time-v "${output_root}.time-v" \
  --telemetry-start "${output_root}.telemetry-start" --telemetry-end "${output_root}.telemetry-end" \
  --pilot-nm "$(python3 -c 'import sys,tomllib;print(tomllib.load(open(sys.argv[1],"rb"))["nm"])' "$manifest_path")" \
  --allocated-mem-bytes "$((SLURM_MEM_PER_NODE*1024*1024))" --admit-parallelism 1
python3 -B "$DQCP_CONTROL_ROOT/validate_external_ope_shard.py" --shard-root "$output_root" \
  --input-lock "$manifest_path" --validation-root "${output_root}.validation"
