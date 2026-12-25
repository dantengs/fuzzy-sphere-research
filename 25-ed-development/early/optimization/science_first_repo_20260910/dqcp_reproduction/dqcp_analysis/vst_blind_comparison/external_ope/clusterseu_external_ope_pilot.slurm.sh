#!/usr/bin/env bash
# Submit only after a site-specific cache adapter and manifest pass validation.
# Pilot one endpoint pair; its telemetry is the admission contract for arrays.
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
: "${DQCP_CONTROL_ROOT:?immutable control root required}"
: "${DQCP_TASK_MANIFEST:?exact pilot manifest required}"
: "${DQCP_OUTPUT_ROOT:?new create-only output root required}"
: "${DQCP_ADAPTER:?site-specific FuzzifiED cache adapter required}"
: "${DQCP_GIT_REVISION:?immutable source commit required}"
: "${DQCP_RUNTIME_PROJECT_ROOT:?audited Julia environment required}" "${DQCP_SOURCE_ROOT:?immutable deployed source required}" "${DQCP_PROJECT_TOML_SHA256:?}" "${DQCP_PROJECT_MANIFEST_SHA256:?}" "${DQCP_KPROJ_SOURCE_SHA256:?}"

test ! -e "$DQCP_OUTPUT_ROOT"
test ! -e "${DQCP_OUTPUT_ROOT}.time-v"; test ! -e "${DQCP_OUTPUT_ROOT}.telemetry-start"; test ! -e "${DQCP_OUTPUT_ROOT}.telemetry-end"
set -o noclobber
test "$(hostname -s)" != "example-node-384-4"
source /etc/profile.d/modules.sh
module purge
module load julia/1.11.7 python/3.13.15
test "$(sha256sum "$DQCP_RUNTIME_PROJECT_ROOT/Project.toml" | awk '{print $1}')" = "$DQCP_PROJECT_TOML_SHA256"
test "$(sha256sum "$DQCP_RUNTIME_PROJECT_ROOT/Manifest.toml" | awk '{print $1}')" = "$DQCP_PROJECT_MANIFEST_SHA256"
test "$(sha256sum "$DQCP_SOURCE_ROOT/dqcp_k_projection/dqcp_k_projection.jl" | awk '{print $1}')" = "$DQCP_KPROJ_SOURCE_SHA256"
export JULIA_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export LC_ALL=C.UTF-8
export DQCP_SOURCE_ROOT
cgroup_root="/sys/fs/cgroup$(awk -F: '$1=="0" {print $3}' /proc/self/cgroup)"
for metric in memory.current memory.peak memory.swap.current memory.swap.peak memory.events; do test -r "$cgroup_root/$metric"; done
cgroup_value(){ cat "$cgroup_root/$1"; }
cgroup_events(){ tr '\n' ';' < "$cgroup_root/memory.events"; }

python3 -B "$DQCP_CONTROL_ROOT/validate_external_ope_manifest.py" "$DQCP_TASK_MANIFEST" --check-files --expected-result-root "$DQCP_OUTPUT_ROOT"
mkdir -p "$(dirname "$DQCP_OUTPUT_ROOT")"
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
} > "${DQCP_OUTPUT_ROOT}.telemetry-start" # deliberately outside create-only result root

scientific_root="${DQCP_OUTPUT_ROOT}.scientific.${SLURM_JOB_ID}"
set +e
python3 -B "$DQCP_CONTROL_ROOT/run_with_resource_telemetry.py" --output "${DQCP_OUTPUT_ROOT}.time-v" -- julia --compiled-modules=no --project="$DQCP_RUNTIME_PROJECT_ROOT" "$DQCP_CONTROL_ROOT/external_ope_cache_worker.jl" \
  --adapter "$DQCP_ADAPTER" --task-manifest "$DQCP_TASK_MANIFEST" --staging-root "$scientific_root" --output-root "$DQCP_OUTPUT_ROOT"
worker_status=$?
set -e

{
  date --iso-8601=seconds
  echo "memory.current=$(cgroup_value memory.current)"
  echo "memory.peak=$(cgroup_value memory.peak)"
  echo "memory.swap.current=$(cgroup_value memory.swap.current)"
  echo "memory.swap.peak=$(cgroup_value memory.swap.peak)"
  echo "memory.events=$(cgroup_events)"
} > "${DQCP_OUTPUT_ROOT}.telemetry-end"
test "$worker_status" -eq 0
python3 -B "$DQCP_CONTROL_ROOT/finalize_external_ope_shard.py" --scientific-root "$scientific_root" \
  --output-root "$DQCP_OUTPUT_ROOT" --time-v "${DQCP_OUTPUT_ROOT}.time-v" \
  --telemetry-start "${DQCP_OUTPUT_ROOT}.telemetry-start" --telemetry-end "${DQCP_OUTPUT_ROOT}.telemetry-end" \
  --pilot-nm "$(python3 -c 'import sys,tomllib;print(tomllib.load(open(sys.argv[1],"rb"))["nm"])' "$DQCP_TASK_MANIFEST")" \
  --allocated-mem-bytes "$((SLURM_MEM_PER_NODE*1024*1024))" --admit-parallelism 1
python3 -B "$DQCP_CONTROL_ROOT/validate_external_ope_shard.py" --shard-root "$DQCP_OUTPUT_ROOT" \
  --input-lock "$DQCP_TASK_MANIFEST" --validation-root "${DQCP_OUTPUT_ROOT}.validation"
