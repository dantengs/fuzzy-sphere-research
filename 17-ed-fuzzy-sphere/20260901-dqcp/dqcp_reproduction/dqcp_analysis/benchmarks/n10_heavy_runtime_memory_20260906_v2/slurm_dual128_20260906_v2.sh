#!/usr/bin/env bash
#SBATCH --job-name=dqcp-n10-bench-d128-v2
#SBATCH --partition=7day
#SBATCH --constraint=amd
#SBATCH --exclude=example-node-384-4
#SBATCH --nodes=1
#SBATCH --ntasks=2
#SBATCH --ntasks-per-socket=1
#SBATCH --cpus-per-task=128
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --mem=360G
#SBATCH --time=1-00:00:00
#SBATCH --no-requeue
#SBATCH --array=3
set -euo pipefail
: "${DQCP_BENCH_SCRIPT_DIR:?deployed benchmark script directory required}"
[[ ! -L "$DQCP_BENCH_SCRIPT_DIR" ]] || { echo "benchmark script directory must not be a symlink" >&2; exit 2; }
script_dir=$(realpath -e -- "$DQCP_BENCH_SCRIPT_DIR")
[[ "${script_dir##*/}" == n10_heavy_runtime_memory_20260906_v2 && \
   -x "$script_dir/run_benchmark_20260906_v2.sh" ]] || {
  echo "invalid benchmark script directory: $script_dir" >&2; exit 2;
}
: "${DQCP_BENCH_ROOT:?benchmark-only root required}"
: "${DQCP_BENCH_PLAN_DIR:?read-only N=10 plan directory required}"
: "${DQCP_BENCH_GENERATOR_DIR:?read-only N=10 generator directory required}"
exec bash "$script_dir/run_benchmark_20260906_v2.sh" --profile=dual128 \
  --workload="${DQCP_BENCH_WORKLOAD:-basis}"
