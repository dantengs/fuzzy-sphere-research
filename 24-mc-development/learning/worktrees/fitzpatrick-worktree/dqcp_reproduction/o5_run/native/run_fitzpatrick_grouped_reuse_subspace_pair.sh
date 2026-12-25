#!/usr/bin/env bash
set -euo pipefail

# PROJECT_DIR OPERATIONS_DIR REFERENCE_DIR CANDIDATE_DIR OUTPUT_DIR GROUP_SIZE NSTATES COMPARE_NSTATES
[[ $# == 8 ]]
project=$(realpath -e -- "$1")
operations=$(realpath -e -- "$2")
reference_dir=$(realpath -e -- "$3")
candidate_dir=$(realpath -e -- "$4")
output_dir=$(realpath -e -- "$5")
group_size=$6
nstates=$7
compare_nstates=$8
[[ "$group_size" -ge 1 ]]
[[ "$nstates" == 112 || "$nstates" == 128 ]]
[[ "$compare_nstates" -ge 2 && "$compare_nstates" -le "$nstates" ]]
[[ "${SLURM_NTASKS:-0}" -eq 2 ]]
[[ "${SLURM_CPUS_PER_TASK:-0}" -eq 1 ]]
[[ "${SLURM_JOB_NUM_NODES:-0}" -eq 1 ]]
[[ "${SLURM_THREADS_PER_CORE:-0}" -eq 1 ]]

record_cgroup_snapshot() {
  local label=$1
  local output="$output_dir/cgroup.compare.${label}.txt"
  local relative current level metric
  : >"$output"
  printf 'label=%s\npid=%s\n' "$label" "$$" >>"$output"
  if [[ -f /sys/fs/cgroup/cgroup.controllers ]]; then
    relative=$(awk -F: '$1 == "0" {print $3}' /proc/self/cgroup)
    current=$(realpath -m -- "/sys/fs/cgroup${relative}")
    printf 'cgroup_version=2\nself_path=%s\n' "$current" >>"$output"
    for level in 0 1 2 3; do
      [[ "$current" == /sys/fs/cgroup* ]] || break
      printf 'level=%s path=%s\n' "$level" "$current" >>"$output"
      for metric in memory.current memory.peak memory.max cpuset.cpus.effective; do
        if [[ -r "$current/$metric" ]]; then
          printf '%s=%s\n' "$metric" "$(<"$current/$metric")" >>"$output"
        fi
      done
      [[ "$current" != /sys/fs/cgroup ]] || break
      current=$(dirname -- "$current")
    done
  else
    relative=$(awk -F: '$2 ~ /(^|,)memory(,|$)/ {print $3; exit}' /proc/self/cgroup)
    current=$(realpath -m -- "/sys/fs/cgroup/memory${relative}")
    printf 'cgroup_version=1\nself_path=%s\n' "$current" >>"$output"
    for level in 0 1 2 3; do
      [[ "$current" == /sys/fs/cgroup/memory* ]] || break
      printf 'level=%s path=%s\n' "$level" "$current" >>"$output"
      for metric in memory.usage_in_bytes memory.max_usage_in_bytes memory.limit_in_bytes; do
        if [[ -r "$current/$metric" ]]; then
          printf '%s=%s\n' "$metric" "$(<"$current/$metric")" >>"$output"
        fi
      done
      [[ "$current" != /sys/fs/cgroup/memory ]] || break
      current=$(dirname -- "$current")
    done
  fi
}

case "${SLURM_STEP_ID:-batch}" in
  batch|-5)
    script=$(realpath -e -- "$0")
    record_cgroup_snapshot before
    set +e
    srun --exact --kill-on-bad-exit=1 \
      --ntasks=2 --ntasks-per-node=2 --cpus-per-task=1 \
      --threads-per-core=1 --cpu-bind=cores \
      "$script" "$@"
    status=$?
    set -e
    record_cgroup_snapshot after
    printf 'srun_exit_code=%s\n' "$status" >"$output_dir/exit.compare.txt"
    exit "$status"
    ;;
  *[!0-9]*|'')
    echo "unexpected Slurm step id: ${SLURM_STEP_ID:-unset}" >&2
    exit 2
    ;;
esac

case "${SLURM_PROCID:-}" in
  0) nm=6 ;;
  1) nm=7 ;;
  *) echo "grouped-reuse subspace pair needs Slurm ranks 0 and 1" >&2; exit 2 ;;
esac

source /etc/profile.d/modules.sh
module purge
module load julia/1.11.7
export JULIA_DEPOT_PATH=/scratch/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot
export JULIA_PKG_PRECOMPILE_AUTO=0 JULIA_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE
export OMP_PLACES=cores OMP_PROC_BIND=close
export FITZPATRICK_GENERATOR="$operations/o5_fitzpatrick_generator.jl"
unset FITZPATRICK_SHIM FUZZIFIED_VEC_KERNEL FUZZIFIED_VEC_GROUP_SIZE FUZZIFIED_VEC_VALIDATE_CSC || true

reference="$reference_dir/n${nm}-baseline/cache"
candidate="$candidate_dir/n${nm}-grouped-reuse-g${group_size}/cache"
output="$output_dir/compare-n${nm}-grouped-reuse-g${group_size}.toml"
exec julia --compiled-modules=no --startup-file=no --threads=1 \
  --project="$project" "$operations/compare_fitzpatrick_n67_cache_subspaces.jl" \
  "$reference" "$candidate" "$nm" "$output" "$nstates" "$nstates" \
  "$compare_nstates" \
  >"$output_dir/compare-n${nm}-grouped-reuse-g${group_size}.out" \
  2>"$output_dir/compare-n${nm}-grouped-reuse-g${group_size}.err"
