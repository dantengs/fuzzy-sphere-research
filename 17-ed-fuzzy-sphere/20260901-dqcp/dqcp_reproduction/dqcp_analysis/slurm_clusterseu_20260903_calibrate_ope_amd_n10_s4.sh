#!/usr/bin/env bash
#SBATCH --job-name=dqcp_cal_ope4_a
#SBATCH --partition=normal
#SBATCH --nodelist=example-node-384-0
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=256
#SBATCH --threads-per-core=1
#SBATCH --exclusive
#SBATCH --mem=260G
#SBATCH --time=12:00:00
#SBATCH --output=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/logs/clusterseu_cal_ope_n10_s4_%j.out
#SBATCH --error=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/logs/clusterseu_cal_ope_n10_s4_%j.err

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
[[ -x "$julia_bin" && -f "$worker" ]] || { echo "Missing runtime or worker" >&2; exit 2; }
actual_worker_sha="$(sha256sum "$worker" | awk '{print $1}')"
[[ "$actual_worker_sha" == "$expected_worker_sha" ]] || { echo "Worker hash mismatch: $actual_worker_sha" >&2; exit 2; }
mkdir "$RUN_ROOT"

export JULIA_DEPOT_PATH="$shared_runtime/depot"
export JULIA_NUM_THREADS=1 JULIA_PKG_PRECOMPILE_AUTO=0
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export OMP_NUM_THREADS=48 OMP_DYNAMIC=FALSE OMP_PROC_BIND=spread OMP_PLACES=threads OMP_WAIT_POLICY=PASSIVE
export OMP_DISPLAY_ENV=VERBOSE OMP_DISPLAY_AFFINITY=TRUE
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
echo "run_root=$RUN_ROOT allocated_physical_cores=$SLURM_CPUS_PER_TASK omp_workers=$OMP_NUM_THREADS"
lscpu
taskset -pc "$$"
grep -E 'Cpus_allowed_list|Mems_allowed_list' /proc/self/status
env | LC_ALL=C sort | grep -E '^(SLURM|OMP|JULIA|OPENBLAS|MKL|BLIS)_'
sha256sum "$0" "$worker"
[[ ! -f "$project_dir/Project.toml" ]] || sha256sum "$project_dir/Project.toml"
[[ ! -f "$project_dir/Manifest.toml" ]] || sha256sum "$project_dir/Manifest.toml"
srun --ntasks=1 --cpus-per-task="$SLURM_CPUS_PER_TASK" --cpu-bind=threads --mem-bind=local bash -c 'echo "step_host=$(hostname)"; taskset -pc "$$"; grep -E "Cpus_allowed_list|Mems_allowed_list" /proc/self/status'

run_monitored 60 srun --ntasks=1 --cpus-per-task="$SLURM_CPUS_PER_TASK" --cpu-bind=threads --mem-bind=local \
  "$julia_bin" --threads=1 --startup-file=no --compiled-modules=no --project="$project_dir" \
  "$worker" \
  --stage=sector --nm=10 --states=50 --v0=-0.9437 --sector-index=4 \
  --num-th="$OMP_NUM_THREADS" --eig-tol=1e-8 --ncv=110 \
  --save-all-states=true --outdir="$RUN_ROOT"

for output in \
  "$RUN_ROOT/weight11_sector_4_states.jls" \
  "$RUN_ROOT/weight11_sector_4.jls" \
  "$RUN_ROOT/weight11_sector_4.csv"; do
  [[ -s "$output" ]] || { echo "Missing or empty output: $output" >&2; exit 3; }
done
[[ "$(wc -l < "$RUN_ROOT/weight11_sector_4.csv")" -eq 51 ]] || { echo "Expected header plus fifty rows" >&2; exit 3; }
awk -F, '
  NR == 1 { for (i = 1; i <= NF; i++) if ($i == "h_residual") residual = i; next }
  residual == 0 { exit 1 }
  { value = $residual + 0; if (value != value || value > 5e-7) exit 1 }
  END { if (NR != 51) exit 1 }
' "$RUN_ROOT/weight11_sector_4.csv" || { echo "Residual validation failed" >&2; exit 3; }
srun --ntasks=1 --cpus-per-task="$SLURM_CPUS_PER_TASK" --cpu-bind=threads --mem-bind=local \
  "$julia_bin" --threads=1 --startup-file=no --compiled-modules=no --project="$project_dir" -e '
    using Serialization
    root = ARGS[1]
    states = open(deserialize, joinpath(root, "weight11_sector_4_states.jls"))
    compact = open(deserialize, joinpath(root, "weight11_sector_4.jls"))
    states.nm == 10 && states.sector_index == 4 && states.basis_dim > 0 || error("invalid state checkpoint metadata")
    length(states.levels) == 50 || error("state checkpoint level count is not fifty")
    all(isfinite(level.energy) && isfinite(level.h_residual) && !isempty(level.state) && all(isfinite, level.state) for level in states.levels) || error("invalid saved level")
    compact.nm == 10 && compact.sector_index == 4 && compact.basis_dim == states.basis_dim || error("compact checkpoint mismatch")
  ' "$RUN_ROOT"
grep -Eq "${SLURM_JOB_ID}(\\.[A-Za-z0-9]+)?\\|" "$sstat_log" || { echo "No valid live sstat sample" >&2; exit 3; }
sha256sum \
  "$RUN_ROOT/weight11_sector_4_states.jls" \
  "$RUN_ROOT/weight11_sector_4.jls" \
  "$RUN_ROOT/weight11_sector_4.csv" \
  "$sstat_log" > "$RUN_ROOT/sha256.txt"
sha256sum -c "$RUN_ROOT/sha256.txt"
echo "finished_utc=$(date -u +%Y-%m-%dT%H:%M:%SZ)"
