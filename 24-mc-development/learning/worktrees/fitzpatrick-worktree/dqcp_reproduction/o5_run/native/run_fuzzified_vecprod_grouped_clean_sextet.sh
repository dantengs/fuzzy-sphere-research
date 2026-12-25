#!/usr/bin/env bash
set -euo pipefail

# PROJECT_DIR OPERATIONS_DIR RESULT_DIR NM SECTOR THREADS WARMUP REPEATS
[[ $# == 8 ]]
project=$(realpath -e -- "$1")
operations=$(realpath -e -- "$2")
result_dir=$(realpath -e -- "$3")
nm=$4
sector=$5
threads=$6
warmup=$7
repeats=$8
[[ "${SLURM_NTASKS:-0}" -eq 6 ]]
[[ "${SLURM_CPUS_PER_TASK:-0}" -eq "$threads" ]]
[[ "$nm" -ge 6 && "$nm" -le 10 ]]
[[ "$threads" -ge 1 ]]

case "${SLURM_PROCID:-}" in
  0) kernel=baseline; selected=original; group_size=8 ;;
  1) kernel=balanced; selected=shim; group_size=8 ;;
  2) kernel=atomic-split; selected=shim; group_size=8 ;;
  3) kernel=grouped-atomic; selected=shim; group_size=4 ;;
  4) kernel=grouped-atomic; selected=shim; group_size=8 ;;
  5) kernel=grouped-atomic; selected=shim; group_size=16 ;;
  *) echo "grouped clean sextet needs Slurm ranks 0 through 5" >&2; exit 2 ;;
esac
label="${kernel}"
[[ "$kernel" == grouped-atomic ]] && label="${kernel}-g${group_size}"

source /etc/profile.d/modules.sh
module purge
module load julia/1.11.7
export JULIA_DEPOT_PATH=/scratch/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot
export JULIA_PKG_PRECOMPILE_AUTO=0 JULIA_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export OMP_NUM_THREADS=$threads OMP_DYNAMIC=FALSE
export OMP_PLACES=cores OMP_PROC_BIND=close OMP_WAIT_POLICY=PASSIVE

shim_args=()
if [[ "$selected" == shim ]]; then
  shim_args+=(--shim="$operations/libfuzzified_vecprod_balanced.so")
fi
time_prefix=()
if [[ -x /usr/bin/time ]]; then
  time_prefix=(/usr/bin/time -v -o "$result_dir/time.${label}.txt")
fi
exec "${time_prefix[@]}" julia --compiled-modules=no --startup-file=no --threads=1 \
  --project="$project" "$operations/benchmark_fuzzified_vecprod.jl" \
  --nm="$nm" --sector="$sector" --threads="$threads" \
  --kernel="$kernel" --group-size="$group_size" "${shim_args[@]}" \
  --warmup="$warmup" --repeats="$repeats" --validate=false \
  >"$result_dir/${label}.out" 2>"$result_dir/${label}.err"
