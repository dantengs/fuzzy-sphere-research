#!/usr/bin/env bash
#SBATCH --job-name=dqcp_smoke_ope_a
#SBATCH --partition=short
#SBATCH --nodelist=example-node-384-0
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --threads-per-core=1
#SBATCH --mem=32G
#SBATCH --time=00:30:00
#SBATCH --output=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/logs/clusterseu_smoke_ope_amd_n6_%j.out
#SBATCH --error=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/logs/clusterseu_smoke_ope_amd_n6_%j.err

set -euo pipefail

job_root=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830
project_dir="$job_root/project"
shared_runtime=/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829
julia_bin="$shared_runtime/runtime/julia-1.10.12/bin/julia"
worker="$project_dir/dqcp_analysis/so5_dqcp_ope_block_clusterseu_20260903.jl"
expected_worker_sha=3102d5d3d579637c25696a794f733d17758cbf17f39785466fbb57665a6a8e0e

: "${RUN_ROOT:?Set RUN_ROOT to a new path below $job_root/results/clusterseu_}"
run_parent="$job_root/results"
run_name="${RUN_ROOT##*/}"
[[ -d "$run_parent" && ! -L "$run_parent" ]] || { echo "Untrusted run parent: $run_parent" >&2; exit 2; }
[[ "$RUN_ROOT" == "$run_parent/$run_name" && "$run_name" == clusterseu_* ]] || {
  echo "RUN_ROOT must be one direct child named clusterseu_* below $run_parent: $RUN_ROOT" >&2
  exit 2
}
[[ ! -e "$RUN_ROOT" ]] || { echo "Refusing existing RUN_ROOT: $RUN_ROOT" >&2; exit 2; }
[[ -x "$julia_bin" ]] || { echo "Julia is not executable: $julia_bin" >&2; exit 2; }
[[ -f "$worker" ]] || { echo "Missing worker: $worker" >&2; exit 2; }
actual_worker_sha="$(sha256sum "$worker" | awk '{print $1}')"
[[ "$actual_worker_sha" == "$expected_worker_sha" ]] || { echo "Worker hash mismatch: $actual_worker_sha" >&2; exit 2; }
mkdir "$RUN_ROOT"

export JULIA_DEPOT_PATH="$shared_runtime/depot"
export JULIA_NUM_THREADS=1
export JULIA_PKG_PRECOMPILE_AUTO=0
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1
export OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK"
export OMP_DYNAMIC=FALSE
export OMP_PROC_BIND=spread
export OMP_PLACES=threads
export OMP_WAIT_POLICY=PASSIVE
export OMP_DISPLAY_ENV=VERBOSE
export OMP_DISPLAY_AFFINITY=TRUE
export OMP_AFFINITY_FORMAT='level=%L thread=%i affinity=%A'

sstat_log="$RUN_ROOT/sstat_live.log"
run_monitored() {
  local interval="$1"
  shift
  local compute_pid monitor_pid rc
  "$@" &
  compute_pid=$!
  (
    while kill -0 "$compute_pid" 2>/dev/null; do
      {
        date -u +sample_utc=%Y-%m-%dT%H:%M:%SZ
        sstat --allsteps --jobs="$SLURM_JOB_ID" --noheader --parsable2 \
          --format=JobID,AveCPU,MaxRSS,MaxVMSize,AveRSS,NTasks || true
      } >> "$sstat_log"
      sleep "$interval"
    done
  ) &
  monitor_pid=$!
  set +e
  wait "$compute_pid"
  rc=$?
  set -e
  kill "$monitor_pid" 2>/dev/null || true
  wait "$monitor_pid" 2>/dev/null || true
  {
    date -u +final_sample_utc=%Y-%m-%dT%H:%M:%SZ
    sstat --allsteps --jobs="$SLURM_JOB_ID" --noheader --parsable2 \
      --format=JobID,AveCPU,MaxRSS,MaxVMSize,AveRSS,NTasks || true
  } >> "$sstat_log"
  return "$rc"
}

echo "job_id=$SLURM_JOB_ID node=$(hostname) started_utc=$(date -u +%Y-%m-%dT%H:%M:%SZ)"
echo "run_root=$RUN_ROOT slurm_cpus=$SLURM_CPUS_PER_TASK omp_workers=$OMP_NUM_THREADS"
lscpu
taskset -pc "$$"
grep -E 'Cpus_allowed_list|Mems_allowed_list' /proc/self/status
env | LC_ALL=C sort | grep -E '^(SLURM|OMP|JULIA|OPENBLAS|MKL|BLIS)_'
sha256sum "$0" "$worker"
[[ ! -f "$project_dir/Project.toml" ]] || sha256sum "$project_dir/Project.toml"
[[ ! -f "$project_dir/Manifest.toml" ]] || sha256sum "$project_dir/Manifest.toml"
srun --ntasks=1 --cpus-per-task="$SLURM_CPUS_PER_TASK" --cpu-bind=threads --mem-bind=local bash -c 'echo "step_host=$(hostname)"; taskset -pc "$$"; grep -E "Cpus_allowed_list|Mems_allowed_list" /proc/self/status'

run_monitored 15 srun --ntasks=1 --cpus-per-task="$SLURM_CPUS_PER_TASK" --cpu-bind=threads --mem-bind=local \
  "$julia_bin" --threads=1 --startup-file=no --compiled-modules=no --project="$project_dir" \
  "$worker" \
  --stage=sector --nm=6 --states=4 --v0=-0.8617 --sector-index=1 \
  --num-th="$OMP_NUM_THREADS" --eig-tol=1e-8 --ncv=8 \
  --save-all-states=true --outdir="$RUN_ROOT"

for output in \
  "$RUN_ROOT/weight11_sector_1_states.jls" \
  "$RUN_ROOT/weight11_sector_1.jls" \
  "$RUN_ROOT/weight11_sector_1.csv"; do
  [[ -s "$output" ]] || { echo "Missing or empty output: $output" >&2; exit 3; }
done
[[ "$(wc -l < "$RUN_ROOT/weight11_sector_1.csv")" -eq 5 ]] || { echo "Expected header plus four rows" >&2; exit 3; }
awk -F, '
  NR == 1 { for (i = 1; i <= NF; i++) if ($i == "h_residual") residual = i; next }
  residual == 0 { exit 1 }
  { value = $residual + 0; if (value != value || value > 5e-7) exit 1 }
  END { if (NR != 5) exit 1 }
' "$RUN_ROOT/weight11_sector_1.csv" || { echo "Residual validation failed" >&2; exit 3; }
srun --ntasks=1 --cpus-per-task="$SLURM_CPUS_PER_TASK" --cpu-bind=threads --mem-bind=local \
  "$julia_bin" --threads=1 --startup-file=no --compiled-modules=no --project="$project_dir" -e '
    using Serialization
    root = ARGS[1]
    states = open(deserialize, joinpath(root, "weight11_sector_1_states.jls"))
    compact = open(deserialize, joinpath(root, "weight11_sector_1.jls"))
    states.nm == 6 && states.sector_index == 1 && states.basis_dim > 0 || error("invalid state checkpoint metadata")
    length(states.levels) == 4 || error("state checkpoint level count is not four")
    all(isfinite(level.energy) && isfinite(level.h_residual) && !isempty(level.state) && all(isfinite, level.state) for level in states.levels) || error("invalid saved level")
    compact.nm == 6 && compact.sector_index == 1 && compact.basis_dim == states.basis_dim || error("compact checkpoint mismatch")
  ' "$RUN_ROOT"
sha256sum \
  "$RUN_ROOT/weight11_sector_1_states.jls" \
  "$RUN_ROOT/weight11_sector_1.jls" \
  "$RUN_ROOT/weight11_sector_1.csv" \
  "$sstat_log" > "$RUN_ROOT/sha256.txt"
sha256sum -c "$RUN_ROOT/sha256.txt"
echo "finished_utc=$(date -u +%Y-%m-%dT%H:%M:%SZ)"
