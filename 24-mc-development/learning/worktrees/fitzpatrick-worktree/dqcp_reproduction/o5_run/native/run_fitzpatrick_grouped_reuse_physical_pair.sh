#!/usr/bin/env bash
set -euo pipefail

# PROJECT_DIR OPERATIONS_DIR RESULT_DIR MODE THREADS GROUP_SIZE NSTATES
[[ $# == 7 ]]
project=$(realpath -e -- "$1")
operations=$(realpath -e -- "$2")
result_dir=$(realpath -e -- "$3")
mode=$4
threads=$5
group_size=$6
nstates=$7
[[ "$mode" == baseline || "$mode" == grouped-reuse ]]
[[ "$threads" -ge 1 && "$group_size" -ge 1 ]]
[[ "$nstates" == 112 || "$nstates" == 128 ]]
[[ "${SLURM_NTASKS:-0}" -eq 2 ]]
[[ "${SLURM_CPUS_PER_TASK:-0}" -eq "$threads" ]]
[[ "${SLURM_JOB_NUM_NODES:-0}" -eq 1 ]]
[[ "${SLURM_THREADS_PER_CORE:-0}" -eq 1 ]]

record_cgroup_snapshot() {
  local label=$1
  local output="$result_dir/cgroup.${mode}.${label}.txt"
  local relative current level metric
  : >"$output"
  printf 'label=%s\nmode=%s\npid=%s\n' "$label" "$mode" "$$" >>"$output"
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

# sbatch starts a single batch shell.  Launch the two independent N=6/N=7
# processes explicitly, then sample the job-parent cgroup after their step has
# exited so the descendant high-water mark is still retained by the parent.
case "${SLURM_STEP_ID:-batch}" in
  batch|-5)
    script=$(realpath -e -- "$0")
    record_cgroup_snapshot before
    set +e
    srun --exact --kill-on-bad-exit=1 \
      --ntasks=2 --ntasks-per-node=2 --cpus-per-task="$threads" \
      --threads-per-core=1 --cpu-bind=cores \
      "$script" "$@"
    status=$?
    set -e
    record_cgroup_snapshot after
    printf 'srun_exit_code=%s\n' "$status" >"$result_dir/exit.${mode}.txt"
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
  *) echo "physical eigensolve pair needs Slurm ranks 0 and 1" >&2; exit 2 ;;
esac

if [[ "$mode" == baseline ]]; then
  label="n${nm}-baseline"
else
  label="n${nm}-grouped-reuse-g${group_size}"
fi
case_root="$result_dir/$label"
mkdir -- "$case_root"

{
  printf 'mode=%s\nnm=%s\nthreads=%s\ngroup_size=%s\nnstates=%s\n' \
    "$mode" "$nm" "$threads" "$group_size" "$nstates"
  printf 'job_id=%s\nstep_id=%s\nprocid=%s\nnode=%s\n' \
    "${SLURM_JOB_ID:-}" "${SLURM_STEP_ID:-}" "${SLURM_PROCID:-}" "${SLURMD_NODENAME:-}"
  printf 'launch=single-node-openmp-no-mpi\n'
  taskset -pc "$$" 2>&1 || true
} >"$case_root/launch.txt"

source /etc/profile.d/modules.sh
module purge
module load julia/1.11.7
export JULIA_DEPOT_PATH=/scratch/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot
export JULIA_PKG_PRECOMPILE_AUTO=0 JULIA_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export OMP_NUM_THREADS=$threads OMP_DYNAMIC=FALSE
export OMP_PLACES=cores OMP_PROC_BIND=close OMP_WAIT_POLICY=PASSIVE
export FITZPATRICK_GENERATOR="$operations/o5_fitzpatrick_generator.jl"
unset FUZZIFIED_VEC_VALIDATE_CSC
if [[ "$mode" == baseline ]]; then
  export FITZPATRICK_SHIM=
  unset FUZZIFIED_VEC_KERNEL FUZZIFIED_VEC_GROUP_SIZE || true
else
  export FITZPATRICK_SHIM="$operations/libfuzzified_vecprod_balanced.so"
  export FUZZIFIED_VEC_KERNEL=grouped-reuse
  export FUZZIFIED_VEC_GROUP_SIZE=$group_size
fi

time_prefix=()
if [[ -x /usr/bin/time ]]; then
  time_prefix=(/usr/bin/time -v -o "$case_root/time.txt")
fi
exec "${time_prefix[@]}" julia --compiled-modules=no --startup-file=no --threads=1 \
  --project="$project" "$operations/run_fitzpatrick_with_lib.jl" \
  --nms="$nm" --nstates="$nstates" --target-nstates="$nstates" \
  --anchor-nstates="$nstates" \
  --scale=current --scalar-delta-max=4.2 --eig-tol=1e-8 --ncv=0 \
  --num-th="$threads" --cache-dir="$case_root/cache" \
  --outdir="$case_root/sector" --stage=sectors --sector-select=00m \
  >"$case_root/solve.out" 2>"$case_root/solve.err"
