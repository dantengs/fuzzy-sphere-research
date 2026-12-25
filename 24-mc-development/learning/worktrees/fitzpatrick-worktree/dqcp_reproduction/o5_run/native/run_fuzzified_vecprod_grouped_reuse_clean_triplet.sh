#!/usr/bin/env bash
set -euo pipefail

# PROJECT_DIR OPERATIONS_DIR RESULT_DIR NM SECTOR THREADS GROUP_SIZE WARMUP REPEATS
[[ $# == 9 ]]
project=$(realpath -e -- "$1")
operations=$(realpath -e -- "$2")
result_dir=$(realpath -e -- "$3")
nm=$4
sector=$5
threads=$6
group_size=$7
warmup=$8
repeats=$9
[[ "${SLURM_NTASKS:-0}" -eq 3 ]]
[[ "${SLURM_CPUS_PER_TASK:-0}" -eq "$threads" ]]
[[ "${SLURM_JOB_NUM_NODES:-0}" -eq 1 ]]
[[ "${SLURM_THREADS_PER_CORE:-0}" -eq 1 ]]
[[ "$nm" -ge 6 && "$nm" -le 10 ]]
[[ "$threads" -ge 1 && "$group_size" -ge 1 ]]

# sbatch starts one batch shell even when --ntasks=3 was requested.  Create the
# three benchmark ranks explicitly; inside the srun step SLURM_STEP_ID is numeric
# and each rank continues to the kernel mapping below.
case "${SLURM_STEP_ID:-batch}" in
  batch|-5)
    script=$(realpath -e -- "$0")
    exec srun --exact --kill-on-bad-exit=1 \
      --ntasks=3 --ntasks-per-node=3 --cpus-per-task="$threads" \
      --threads-per-core=1 --cpu-bind=cores \
      "$script" "$@"
    ;;
  *[!0-9]*|'')
    echo "unexpected Slurm step id: ${SLURM_STEP_ID:-unset}" >&2
    exit 2
    ;;
esac

case "${SLURM_PROCID:-}" in
  0) kernel=baseline; selected=original; label=baseline ;;
  1) kernel=grouped-atomic; selected=shim; label=grouped-atomic-g${group_size} ;;
  2) kernel=grouped-reuse; selected=shim; label=grouped-reuse-g${group_size} ;;
  *) echo "clean triplet needs Slurm ranks 0, 1, and 2" >&2; exit 2 ;;
esac

source /etc/profile.d/modules.sh
module purge
module load julia/1.11.7
export JULIA_DEPOT_PATH=/scratch/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot
export JULIA_PKG_PRECOMPILE_AUTO=0 JULIA_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export OMP_NUM_THREADS=$threads OMP_DYNAMIC=FALSE
export OMP_PLACES=cores OMP_PROC_BIND=close OMP_WAIT_POLICY=PASSIVE
unset FUZZIFIED_VEC_VALIDATE_CSC

shim_args=()
if [[ "$selected" == shim ]]; then
  shim_args+=(--shim="$operations/libfuzzified_vecprod_balanced.so")
fi

exec /usr/bin/time -v -o "$result_dir/time.${label}.txt" \
  julia --compiled-modules=no --startup-file=no --threads=1 \
  --project="$project" "$operations/benchmark_fuzzified_vecprod.jl" \
  --nm="$nm" --sector="$sector" --threads="$threads" \
  --kernel="$kernel" --group-size="$group_size" "${shim_args[@]}" \
  --warmup="$warmup" --repeats="$repeats" --validate=false \
  >"$result_dir/${label}.out" 2>"$result_dir/${label}.err"
