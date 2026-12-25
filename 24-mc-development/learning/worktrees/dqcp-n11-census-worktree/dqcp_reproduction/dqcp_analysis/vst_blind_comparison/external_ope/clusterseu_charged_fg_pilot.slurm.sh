#!/usr/bin/env bash
# Read/compute exactly one charged endpoint pair before any production array.
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --exclude=example-node-384-4
#SBATCH --open-mode=append
#SBATCH --no-requeue
set -euo pipefail
umask 077
: "${DQCP_CONTROL_ROOT:?}" "${DQCP_TASK_MANIFEST:?}" "${DQCP_OUTPUT_ROOT:?}" "${DQCP_RUNTIME_PROJECT_ROOT:?}" "${DQCP_SOURCE_ROOT:?}" "${DQCP_SOURCE_COMMIT:?}" "${DQCP_PROJECT_TOML_SHA256:?}" "${DQCP_PROJECT_MANIFEST_SHA256:?}" "${DQCP_KPROJ_SOURCE_SHA256:?}" "${SLURM_JOB_ID:?}" "${SLURM_CPUS_PER_TASK:?}" "${SLURM_MEM_PER_NODE:?}"
test ! -e "$DQCP_OUTPUT_ROOT"; test ! -e "$DQCP_OUTPUT_ROOT.time-v"; test ! -e "$DQCP_OUTPUT_ROOT.pilot_start"; test ! -e "$DQCP_OUTPUT_ROOT.pilot_end"; test ! -e "$DQCP_OUTPUT_ROOT.validation.json"; test ! -e "$DQCP_OUTPUT_ROOT.SUCCESS"
test "$(hostname -s)" != "example-node-384-4"
source /etc/profile.d/modules.sh; module purge; module load julia/1.11.7 python/3.13.15
allocated_time_seconds="$(python3 -B "$DQCP_CONTROL_ROOT/collect_charged_pilot_scheduler_receipt.py" duration --job-id "$SLURM_JOB_ID")"
test "$allocated_time_seconds" -gt 0
test "$(sha256sum "$DQCP_RUNTIME_PROJECT_ROOT/Project.toml" | awk '{print $1}')" = "$DQCP_PROJECT_TOML_SHA256"
test "$(sha256sum "$DQCP_RUNTIME_PROJECT_ROOT/Manifest.toml" | awk '{print $1}')" = "$DQCP_PROJECT_MANIFEST_SHA256"
test "$(sha256sum "$DQCP_SOURCE_ROOT/dqcp_k_projection/dqcp_k_projection.jl" | awk '{print $1}')" = "$DQCP_KPROJ_SOURCE_SHA256"
export JULIA_NUM_THREADS="$SLURM_CPUS_PER_TASK" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 LC_ALL=C.UTF-8
export DQCP_SOURCE_ROOT
mkdir -p "$(dirname "$DQCP_OUTPUT_ROOT")"
python3 -B "$DQCP_CONTROL_ROOT/validate_charged_fg_manifest.py" "$DQCP_TASK_MANIFEST" --expected-result-root "$DQCP_OUTPUT_ROOT" --expected-threads "$SLURM_CPUS_PER_TASK" --expected-source-commit "$DQCP_SOURCE_COMMIT" --expected-runtime-project-root "$DQCP_RUNTIME_PROJECT_ROOT" --expected-source-root "$DQCP_SOURCE_ROOT" --worker "$DQCP_CONTROL_ROOT/charged_fg_minimal_worker.jl" --check-deployment
julia --compiled-modules=no --project="$DQCP_RUNTIME_PROJECT_ROOT" "$DQCP_CONTROL_ROOT/charged_fg_manifest_preflight.jl" "$DQCP_TASK_MANIFEST"
cgroup_root="/sys/fs/cgroup$(awk -F: '$1=="0" {print $3}' /proc/self/cgroup)"
for metric in memory.current memory.peak memory.swap.current memory.swap.peak memory.events; do test -r "$cgroup_root/$metric"; done
cgroup_value(){ cat "$cgroup_root/$1"; }
cgroup_events(){ tr '\n' ';' < "$cgroup_root/memory.events"; }
set -o noclobber
{ echo "started=$(date --iso-8601=seconds)"; echo "job_id=$SLURM_JOB_ID"; echo "node=$(hostname)"; echo "cpus=$SLURM_CPUS_PER_TASK"; echo "cpu_affinity=$(taskset -pc $$)"; echo "threads=$JULIA_NUM_THREADS"; echo "cgroup_root=$cgroup_root"; echo "memory_current=$(cgroup_value memory.current)"; echo "memory_peak=$(cgroup_value memory.peak)"; echo "memory_swap=$(cgroup_value memory.swap.current)"; echo "memory_swap_peak=$(cgroup_value memory.swap.peak)"; echo "memory_events=$(cgroup_events)"; } > "$DQCP_OUTPUT_ROOT.pilot_start"
set +e
python3 -B "$DQCP_CONTROL_ROOT/run_with_resource_telemetry.py" --output "$DQCP_OUTPUT_ROOT.time-v" -- julia --compiled-modules=no --project="$DQCP_RUNTIME_PROJECT_ROOT" "$DQCP_CONTROL_ROOT/charged_fg_minimal_worker.jl" --manifest "$DQCP_TASK_MANIFEST" --outdir "$DQCP_OUTPUT_ROOT"
worker_status=$?
set -e
{ echo "ended=$(date --iso-8601=seconds)"; echo "memory_current=$(cgroup_value memory.current)"; echo "memory_peak=$(cgroup_value memory.peak)"; echo "memory_swap=$(cgroup_value memory.swap.current)"; echo "memory_swap_peak=$(cgroup_value memory.swap.peak)"; echo "memory_events=$(cgroup_events)"; } > "$DQCP_OUTPUT_ROOT.pilot_end"
test "$worker_status" -eq 0
python3 -B "$DQCP_CONTROL_ROOT/validate_charged_fg_shard.py" "$DQCP_OUTPUT_ROOT" --manifest "$DQCP_TASK_MANIFEST" --time-v "$DQCP_OUTPUT_ROOT.time-v" --pilot-start "$DQCP_OUTPUT_ROOT.pilot_start" --pilot-end "$DQCP_OUTPUT_ROOT.pilot_end" --allocated-mem-bytes "$((SLURM_MEM_PER_NODE*1024*1024))" --allocated-time-seconds "$allocated_time_seconds"
