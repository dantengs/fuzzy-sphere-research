#!/usr/bin/env bash
set -euo pipefail
umask 077

schema=dqcp-n10-heavy-runtime-memory-benchmark/20260906-v2
root_basename=dqcp_n10_heavy_runtime_memory_20260906_v2
script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
analysis_dir=$(cd -- "$script_dir/../.." && pwd -P)
project_dir=$(cd -- "$analysis_dir/.." && pwd -P)
worker="$script_dir/benchmark_worker_20260906_v2.jl"
guard="$script_dir/cgroup_guard_20260906_v2.sh"

profile=
workload=basis
shard_index=${SLURM_ARRAY_TASK_ID:-3}
dry_run=false
for arg in "$@"; do
  case "$arg" in
    --profile=*) profile=${arg#*=} ;;
    --workload=*) workload=${arg#*=} ;;
    --shard-index=*) shard_index=${arg#*=} ;;
    --dry-run) dry_run=true ;;
    *) echo "unknown benchmark argument: $arg" >&2; exit 2 ;;
  esac
done

case "$profile" in
  single48) process_count=1; omp_threads=48; sector=pair ;;
  single128) process_count=1; omp_threads=128; sector=pair ;;
  single256) process_count=1; omp_threads=256; sector=pair ;;
  dual128) process_count=2; omp_threads=128; sector=auto ;;
  *) echo "profile must be single48, single128, single256, or dual128" >&2; exit 2 ;;
esac
[[ "$workload" == basis || "$workload" == cache ]] || {
  echo "workload must be basis or cache" >&2; exit 2;
}
[[ "$shard_index" =~ ^(3|8)$ ]] || {
  echo "only the two registered N=10 heavy shard indices 3 and 8 are permitted" >&2; exit 2;
}

benchmark_root=${DQCP_BENCH_ROOT:-}
if [[ -z "$benchmark_root" && "$dry_run" == true ]]; then
  benchmark_root="/BENCHMARK_DRY_RUN/benchmarks/$root_basename"
fi
[[ -n "$benchmark_root" ]] || { echo "DQCP_BENCH_ROOT is required" >&2; exit 2; }
benchmark_root=$(realpath -m -- "$benchmark_root")
export DQCP_BENCH_ROOT="$benchmark_root"
[[ "${benchmark_root##*/}" == "$root_basename" ]] || {
  echo "benchmark root basename must be $root_basename" >&2; exit 2;
}
case "/$benchmark_root/" in
  */benchmarks/"$root_basename"/) ;;
  *) echo "benchmark root must be under a directory named benchmarks" >&2; exit 2 ;;
esac
case "/$benchmark_root/" in
  */results/*|*/clusterseu_prod_*) echo "production/result paths are forbidden" >&2; exit 2 ;;
esac
[[ ! -L "$benchmark_root" ]] || { echo "benchmark root must not be a symlink" >&2; exit 2; }

plan_dir=${DQCP_BENCH_PLAN_DIR:-/BENCHMARK_INPUT_REQUIRED/plans_v6/nm10}
generator_dir=${DQCP_BENCH_GENERATOR_DIR:-/BENCHMARK_INPUT_REQUIRED/generator_n10}
julia_bin=${DQCP_BENCH_JULIA:-/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/runtime/julia-1.10.12/bin/julia}
reference_root=${DQCP_BENCH_REFERENCE_ROOT:-}
shard_plan="$plan_dir/shard_plan.csv"
shard_id=${DQCP_BENCH_SHARD_ID:-}
e0=${DQCP_BENCH_E0:-}

# This benchmark is tied to the production runtime depot.  Do not inherit an
# interactive depot: every Julia invocation receives this exact environment.
export JULIA_DEPOT_PATH=/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot
export JULIA_PKG_PRECOMPILE_AUTO=0

runtime_preflight() {
  "$julia_bin" --startup-file=no --compiled-modules=no "--project=$project_dir" -e \
    'using FuzzifiED; VERSION == v"1.10.12" || error("Julia VERSION mismatch: $(VERSION)"); Base.pkgversion(FuzzifiED) == v"1.3.0" || error("FuzzifiED version mismatch: $(Base.pkgversion(FuzzifiED))"); println("runtime=PASS"); println("julia_version=", VERSION); println("fuzzified_version=", Base.pkgversion(FuzzifiED)); println("JULIA_DEPOT_PATH=", ENV["JULIA_DEPOT_PATH"]); println("JULIA_PKG_PRECOMPILE_AUTO=", ENV["JULIA_PKG_PRECOMPILE_AUTO"])'
}

run_julia() {
  runtime_preflight
  "$julia_bin" "$@"
}

if [[ -z "$shard_id" && -f "$shard_plan" ]]; then
  shard_id=$(awk -F, -v row="$((shard_index + 1))" 'NR==row {print $5}' "$shard_plan")
fi
[[ -n "$shard_id" ]] || shard_id="DRY_RUN_SHARD_INDEX_$shard_index"
if [[ -z "$e0" && -f "$plan_dir/physical_multiplet_membership.csv" ]]; then
  e0=$(awk -F, '$7==0 {print $6; exit}' "$plan_dir/physical_multiplet_membership.csv")
fi
[[ -n "$e0" ]] || e0=nan

run_token=${SLURM_JOB_ID:-dryrun}-${profile}-s${shard_index}
run_root=$(realpath -m -- "$benchmark_root/runs/$run_token")
case "$run_root/" in "$benchmark_root"/*) ;; *) echo "run path escaped benchmark root" >&2; exit 2 ;; esac

common_worker_args=(
  "--profile=$profile" "--workload=$workload" "--nm=10" "--shard-id=$shard_id"
  "--shard-plan=$shard_plan" "--generator-dir=$generator_dir" "--e0=$e0"
  "--ncv=160" "--states=72" "--eig-tol=1e-8"
)

srun_args=(--nodes=1 "--ntasks=$process_count" "--cpus-per-task=$omp_threads"
  --kill-on-bad-exit=1
  --threads-per-core=1 --hint=nomultithread --cpu-bind=cores --mem-bind=local)
if [[ "$profile" == dual128 ]]; then
  srun_args+=(--ntasks-per-socket=1 --distribution=block:block)
fi

print_plan() {
  printf 'schema=%s\n' "$schema"
  printf 'dry_run=%s\nprofile=%s\nprocess_count=%s\nomp_threads_per_process=%s\n' \
    "$dry_run" "$profile" "$process_count" "$omp_threads"
  printf 'sector_mode=%s\nworkload=%s\nshard_index=%s\nshard_id=%s\n' \
    "$sector" "$workload" "$shard_index" "$shard_id"
  printf 'benchmark_root=%s\nrun_root=%s\n' "$benchmark_root" "$run_root"
  printf 'reference_root=%s\n' "$reference_root"
  printf 'memory_policy=PASS<=330GiB,AMBER=(330,340]GiB,HARD_ABORT>340GiB\n'
  printf 'command='
  printf '%q ' srun "${srun_args[@]}" env "JULIA_DEPOT_PATH=$JULIA_DEPOT_PATH" \
    "JULIA_PKG_PRECOMPILE_AUTO=$JULIA_PKG_PRECOMPILE_AUTO" "JULIA_NUM_THREADS=1" \
    "OPENBLAS_NUM_THREADS=1" "MKL_NUM_THREADS=1" "OMP_NUM_THREADS=$omp_threads" \
    "OMP_PLACES=cores" "OMP_PROC_BIND=spread" "OMP_MAX_ACTIVE_LEVELS=1" \
    "$julia_bin" --threads=1 --startup-file=no --compiled-modules=no "--project=$project_dir" \
    "$worker" "${common_worker_args[@]}" "--sector=$sector"
  printf '\n'
}

if [[ "$dry_run" == true ]]; then
  print_plan
  run_julia --startup-file=no --threads=1 "--project=$project_dir" "$worker" \
    "--profile=$profile" "--workload=$workload" "--sector=$sector" --rank=0 \
    --nm=10 --dry-run=true
  if [[ "$profile" == dual128 ]]; then
    run_julia --startup-file=no --threads=1 "--project=$project_dir" "$worker" \
      "--profile=$profile" "--workload=$workload" --sector=auto --rank=1 \
      --nm=10 --dry-run=true
  fi
  exit 0
fi

[[ -n "${SLURM_JOB_ID:-}" ]] || { echo "non-dry benchmark requires a Slurm allocation" >&2; exit 2; }
[[ -x "$julia_bin" && -f "$worker" && ! -L "$worker" && -f "$guard" && ! -L "$guard" ]] || {
  echo "invalid benchmark runtime artifacts" >&2; exit 2;
}
for path in "$shard_plan" "$plan_dir/physical_multiplet_membership.csv" \
            "$generator_dir/summary.csv" "$generator_dir/generator_coefficients.csv"; do
  [[ -f "$path" && ! -L "$path" && -s "$path" ]] || { echo "invalid benchmark input: $path" >&2; exit 2; }
done
[[ "$shard_id" =~ ^n10_pair_[0-9][0-9]_[0-9][0-9]$ && "$e0" != nan ]] || {
  echo "invalid shard id or e0" >&2; exit 2;
}
if [[ -n "$reference_root" ]]; then
  reference_root=$(realpath -- "$reference_root")
  case "$reference_root/" in "$benchmark_root"/runs/*) ;; *) echo "reference must be an earlier isolated benchmark run" >&2; exit 2 ;; esac
  [[ -d "$reference_root" && ! -L "$reference_root" && "$reference_root" != "$run_root" ]] || {
    echo "invalid comparison reference" >&2; exit 2;
  }
fi
[[ "${SLURM_NTASKS:-$process_count}" == "$process_count" && \
   "${SLURM_CPUS_PER_TASK:-$omp_threads}" == "$omp_threads" ]] || {
  echo "Slurm allocation does not match benchmark profile" >&2; exit 2;
}
model_name=$(LC_ALL=C lscpu | awk -F: '$1 ~ /Model name/ {sub(/^[[:space:]]+/,"",$2); print $2; exit}')
[[ "$model_name" == *"AMD EPYC 9755"* ]] || { echo "benchmark requires AMD EPYC 9755" >&2; exit 2; }
host_short=$(hostname -s)
[[ "$host_short" != "example-node-384-4" ]] || {
  echo "reserved host example-node-384-4 is forbidden at runtime" >&2; exit 2;
}
if [[ "$profile" == dual128 ]]; then
  sockets=$(LC_ALL=C lscpu | awk -F: '$1 ~ /^Socket\(s\)/ {gsub(/[[:space:]]/,"",$2); print $2; exit}')
  [[ "$sockets" =~ ^[2-9][0-9]*$ ]] || { echo "dual128 requires at least two sockets" >&2; exit 2; }
fi
[[ ! -e "$run_root" && ! -L "$run_root" ]] || { echo "refuse existing benchmark run root" >&2; exit 2; }
mkdir -p -- "$(dirname -- "$run_root")"
mkdir -- "$run_root"
print_plan > "$run_root/launch_plan.txt"
{
  printf 'schema=%s\n' "$schema"
  for name in SLURM_JOB_ID SLURM_ARRAY_TASK_ID SLURM_NTASKS SLURM_CPUS_PER_TASK \
              DQCP_BENCH_ROOT DQCP_BENCH_PLAN_DIR DQCP_BENCH_GENERATOR_DIR \
              DQCP_BENCH_WORKLOAD JULIA_DEPOT_PATH JULIA_PKG_PRECOMPILE_AUTO; do
    printf '%s=%s\n' "$name" "${!name:-}"
  done
} > "$run_root/environment.txt"
runtime_preflight > "$run_root/runtime_preflight.txt"
LC_ALL=C lscpu -e=CPU,CORE,SOCKET,NODE,ONLINE > "$run_root/lscpu_topology.txt"
if command -v numactl >/dev/null 2>&1; then numactl --hardware > "$run_root/numa_hardware.txt"; fi
if command -v scontrol >/dev/null 2>&1; then scontrol show job "$SLURM_JOB_ID" > "$run_root/slurm_job.txt"; fi

launch=(srun "${srun_args[@]}" env "JULIA_DEPOT_PATH=$JULIA_DEPOT_PATH"
  "JULIA_PKG_PRECOMPILE_AUTO=$JULIA_PKG_PRECOMPILE_AUTO" "JULIA_NUM_THREADS=1"
  "OPENBLAS_NUM_THREADS=1" "MKL_NUM_THREADS=1" "OMP_NUM_THREADS=$omp_threads" "OMP_PLACES=cores"
  "OMP_PROC_BIND=spread" "OMP_MAX_ACTIVE_LEVELS=1" "$julia_bin" --threads=1
  --startup-file=no --compiled-modules=no "--project=$project_dir" "$worker"
  "${common_worker_args[@]}" "--sector=$sector")

mkdir -- "$run_root/workers"
export DQCP_BENCH_WORKERS_ROOT="$run_root/workers"
setsid "${launch[@]}" &
step_pid=$!
controller_pid=$$
controller_pgid=$(ps -o pgid= -p "$controller_pid" | tr -d ' ')
controller_sid=$(ps -o sid= -p "$controller_pid" | tr -d ' ')
step_identity=
for _ in 1 2 3 4 5 6 7 8 9 10; do
  step_identity=$(ps -o pid= -o pgid= -o sid= -p "$step_pid" 2>/dev/null | xargs || true)
  [[ -n "$step_identity" ]] && break
  sleep 0.1
done
if [[ -z "$step_identity" ]]; then
  wait "$step_pid" 2>/dev/null || true
  echo "setsid child was not alive for identity verification" >&2
  exit 3
fi
read -r observed_pid step_pgid step_sid <<< "$step_identity"
if [[ "$observed_pid" != "$step_pid" || "$step_pgid" != "$step_pid" || \
      "$step_sid" != "$step_pid" || "$step_pgid" == "$controller_pgid" || \
      "$step_sid" == "$controller_sid" ]]; then
  kill -TERM "$step_pid" 2>/dev/null || true
  wait "$step_pid" 2>/dev/null || true
  echo "setsid PID/PGID/SID isolation verification failed" >&2
  exit 3
fi
{
  printf 'role\tpid\tpgid\tsid\n'
  printf 'controller\t%s\t%s\t%s\n' "$controller_pid" "$controller_pgid" "$controller_sid"
  printf 'benchmark_step\t%s\t%s\t%s\n' "$observed_pid" "$step_pgid" "$step_sid"
} > "$run_root/process_group_identity.tsv"
guard_ready="$run_root/cgroup_guard.ready"
bash "$guard" --pid="$step_pid" --pgid="$step_pgid" --log="$run_root/cgroup_memory.tsv" \
  --ready="$guard_ready" --interval=2 &
guard_pid=$!
for _ in 1 2 3 4 5 6 7 8 9 10; do
  [[ -f "$guard_ready" ]] && break
  kill -0 "$guard_pid" 2>/dev/null || break
  sleep 0.2
done
if [[ ! -f "$guard_ready" ]]; then
  kill -TERM -- "-$step_pgid" 2>/dev/null || true
  wait "$step_pid" 2>/dev/null || true
  wait "$guard_pid" 2>/dev/null || true
  echo "cgroup guard failed before readiness; benchmark step terminated" >&2
  exit 3
fi
step_rc=0; wait "$step_pid" || step_rc=$?
guard_rc=0; wait "$guard_pid" || guard_rc=$?
printf 'step_exit=%s\nguard_exit=%s\n' "$step_rc" "$guard_rc" > "$run_root/exit_status.txt"
(( guard_rc != 42 )) || {
  printf 'hard memory limit exceeded\n' > "$run_root/MEMORY_HARD_ABORT"
  echo "memory hard-abort triggered" >&2
  exit 42
}
(( guard_rc != 43 )) || {
  printf 'OOM event or nonzero swap observed\n' > "$run_root/MEMORY_OOM_SWAP_HOLD"
  echo "OOM or swap HOLD triggered" >&2
  exit 43
}
(( step_rc == 0 && guard_rc == 0 )) || exit 1
python3 "$script_dir/postrun_gate_20260906_v2.py" --run-root="$run_root" \
  --profile="$profile" --out="$run_root/postrun_gate.tsv"
[[ -f "$run_root/POSTRUN_GATE_PASS" ]] || { echo "postrun affinity/runtime gate did not pass" >&2; exit 4; }
find "$run_root/workers" -type f -name '*fingerprint.tsv' -print0 | sort -z | xargs -0 -r sha256sum > "$run_root/fingerprint_manifest.sha256"
peak_bytes=$(awk -F'\t' 'NR>1 && $5+0>m {m=$5+0} END {printf "%.0f",m}' "$run_root/cgroup_memory.tsv")
if (( peak_bytes <= 330 * 1024 * 1024 * 1024 )); then memory_verdict=PASS; else memory_verdict=AMBER; fi
printf 'observed_peak_bytes=%s\nverdict=%s\n' "$peak_bytes" "$memory_verdict" > "$run_root/memory_verdict.txt"
if [[ "$memory_verdict" != PASS ]]; then
  printf 'peak exceeded the 330 GiB admission ceiling\n' > "$run_root/MEMORY_AMBER_HOLD"
  [[ "$workload" != cache ]] || printf '%s\n' "$schema" > "$run_root/BENCHMARK_RAW_COMPLETE"
  printf '%s\n' "$schema" > "$run_root/BENCHMARK_DIAGNOSTIC_COMPLETE"
  exit 0
fi
if [[ "$workload" == cache ]]; then
  printf '%s\n' "$schema" > "$run_root/BENCHMARK_RAW_COMPLETE"
  if [[ -z "$reference_root" ]]; then
    printf 'reference comparison required before this cache is usable\n' > "$run_root/COMPARISON_REQUIRED"
    exit 0
  fi
  run_julia --threads=1 --startup-file=no --compiled-modules=no "--project=$project_dir" \
    "$script_dir/compare_benchmark_outputs_20260906_v2.jl" \
    "--reference=$reference_root" "--candidate=$run_root" "--out=$run_root/comparison.tsv"
  [[ -f "$run_root/COMPARISON_PASS" ]] || { echo "comparison did not publish PASS" >&2; exit 5; }
  printf '%s\n' "$schema" > "$run_root/CACHE_USABLE"
fi
printf '%s\n' "$schema" > "$run_root/BENCHMARK_COMPLETE"
