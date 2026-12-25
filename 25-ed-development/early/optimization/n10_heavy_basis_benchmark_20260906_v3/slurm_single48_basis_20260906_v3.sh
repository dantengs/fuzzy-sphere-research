#!/usr/bin/env bash
#SBATCH --job-name=dqcp-n10-v3-basis
#SBATCH --partition=7day
#SBATCH --constraint=amd
#SBATCH --nodelist=example-node-384-0
#SBATCH --exclude=example-node-384-4
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=48
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --mem=330G
#SBATCH --time=2-00:00:00
#SBATCH --no-requeue
set -euo pipefail
umask 077
module purge
root=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/benchmarks/n10_heavy_basis_benchmark_20260906_v3
julia=/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/runtime/julia-1.10.12/bin/julia
project=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/project
depot=/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot
dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
[[ "$dir" == "$root" && ! -L "$root" && -x "$julia" && "$SLURM_NTASKS" == 1 && "$SLURM_CPUS_PER_TASK" == 48 ]] || exit 2
[[ "$(hostname -s)" == example-node-384-0 && "$(lscpu | awk -F: '/Vendor ID/ {gsub(/ /,"",$2);print $2}')" == AuthenticAMD ]] || exit 2
bash "$dir/verify_package_20260906_v3.sh" --external-receipt="$root/DEPLOYMENT_RECEIPT.sha256"
run="$root/runs/${SLURM_JOB_ID:?}"; [[ ! -e "$run" && ! -L "$run" ]] || exit 2; mkdir -p "$root/runs"; mkdir "$run"; mkdir "$run/writer"
barrier="$run/guard.barrier"; ready="$run/guard.ready"; task_cgroup="$run/task.cgroup"
# The parked srun resolves the exact cgroup only after the guard publishes it;
# no FuzzifiED work is eligible to begin until this barrier exists.
env -i PATH=/usr/bin:/bin HOME=/nonexistent JULIA_DEPOT_PATH="$depot" JULIA_PKG_PRECOMPILE_AUTO=0 JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 OMP_NUM_THREADS=48 OMP_PLACES=cores OMP_PROC_BIND=spread OMP_MAX_ACTIVE_LEVELS=1 \
 setsid srun --ntasks=1 --cpus-per-task=48 --kill-on-bad-exit=1 --cpu-bind=cores --mem-bind=local bash -c '
   rel=$(grep ^0:: /proc/self/cgroup | cut -d: -f3); cg=/sys/fs/cgroup/${rel#/}
   [[ -n "$rel" && "$rel" != / && -d "$cg" ]] || exit 97; printf "%s\n" "$(realpath -e -- "$cg")" > "$2"
   while [[ ! -f "$1" ]]; do sleep .1; done
   cg=$(<"$2"); exec env DQCP_V3_ROOT="$3" DQCP_V3_CGROUP="$cg" "$4" --threads=1 --startup-file=no --compiled-modules=no --project="$5" "$6" --mode=build --task=3 --outdir="$7"
 ' bash "$barrier" "$task_cgroup" "$root" "$julia" "$project" "$dir/basis_worker_20260906_v3.jl" "$run/writer" & target=$!
pgid=$(ps -o pgid= -p "$target" | tr -d ' ')
for _ in {1..30}; do [[ -f "$task_cgroup" ]] && break; sleep .1; done
[[ -f "$task_cgroup" ]] || { kill -TERM -- "-$pgid" 2>/dev/null || true; exit 3; }
cg=$(<"$task_cgroup")
bash "$dir/cgroup_guard_20260906_v3.sh" --pid="$target" --cgroup="$cg" --pgid="$pgid" --ready="$ready" --log="$run/cgroup.tsv" --kill-at-gib=330 & guard=$!
for _ in {1..30}; do [[ -f "$ready" ]] && break; sleep .1; done
[[ -f "$ready" ]] || { kill -TERM -- "-$pgid" 2>/dev/null || true; exit 3; }
[[ "$(<"$ready")" == "$cg" ]] || exit 3
touch "$barrier"; trc=0; wait "$target" || trc=$?; grc=0; wait "$guard" || grc=$?
[[ "$trc" == 0 && "$grc" == 0 ]] || exit 4
# The verifier is a second Slurm task/process.  It derives its own exact
# non-root cgroup inside the task rather than inheriting a batch-shell path.
env -i PATH=/usr/bin:/bin HOME=/nonexistent JULIA_DEPOT_PATH="$depot" JULIA_PKG_PRECOMPILE_AUTO=0 JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 OMP_NUM_THREADS=48 OMP_PLACES=cores OMP_PROC_BIND=spread OMP_MAX_ACTIVE_LEVELS=1 \
  srun --ntasks=1 --cpus-per-task=48 --kill-on-bad-exit=1 --cpu-bind=cores --mem-bind=local bash -c '
    rel=$(grep ^0:: /proc/self/cgroup | cut -d: -f3); cg=/sys/fs/cgroup/${rel#/}
    [[ -n "$rel" && "$rel" != / && -d "$cg" ]] || exit 97
    exec env DQCP_V3_ROOT="$1" DQCP_V3_CGROUP="$(realpath -e -- "$cg")" "$2" --threads=1 --startup-file=no --compiled-modules=no --project="$3" "$4" --mode=verify --task=3 --outdir="$5" --fingerprint="$6"
  ' bash "$root" "$julia" "$project" "$dir/basis_worker_20260906_v3.jl" "$run/writer" "$run/writer/basis_fingerprint.tsv"
[[ -f "$run/writer/INDEPENDENT_REVERIFY_PASS" ]] || exit 5
peak=$(awk -F'\t' 'NR>1&&$3+0>m{m=$3+0}END{print m+0}' "$run/cgroup.tsv"); swap=$(awk -F'\t' 'NR>1&&$4+0>m{m=$4+0}END{print m+0}' "$run/cgroup.tsv"); oom=$(awk -F'\t' 'NR>1&&$5+0>m{m=$5+0}END{print m+0}' "$run/cgroup.tsv")
printf 'peak_bytes=%s\nswap_bytes=%s\noom_kill=%s\ncgroup=%s\n' "$peak" "$swap" "$oom" "$cg" > "$run/cgroup_summary.tsv"
((peak<=330*1024*1024*1024 && swap==0 && oom==0)) || exit 6
lscpu > "$run/cpu_topology.txt"; numactl --hardware > "$run/numa.txt" 2>&1 || true
printf 'dqcp-n10-heavy-basis-benchmark/20260906-v3\n' > "$run/BENCHMARK_COMPLETE"
