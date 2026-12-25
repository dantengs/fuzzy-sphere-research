#!/usr/bin/env bash
set -euo pipefail

# PROJECT_DIR OPERATIONS_DIR RESULT_DIR THREADS GROUP_SIZE NSTATES
[[ $# == 6 ]]
project=$(realpath -e -- "$1")
operations=$(realpath -e -- "$2")
result_dir=$(realpath -e -- "$3")
threads=$4
group_size=$5
nstates=$6
[[ "${SLURM_NTASKS:-0}" -eq 2 ]]
[[ "${SLURM_CPUS_PER_TASK:-0}" -eq "$threads" ]]
[[ "$threads" -ge 1 && "$group_size" -ge 1 ]]
[[ "$nstates" == 112 || "$nstates" == 128 ]]

case "${SLURM_PROCID:-}" in
  0) nm=6 ;;
  1) nm=7 ;;
  *) echo "grouped eigensolve pair needs Slurm ranks 0 and 1" >&2; exit 2 ;;
esac
case_root="$result_dir/n${nm}-grouped-atomic-g${group_size}"
mkdir -- "$case_root"

source /etc/profile.d/modules.sh
module purge
module load julia/1.11.7
export JULIA_DEPOT_PATH=/scratch/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot
export JULIA_PKG_PRECOMPILE_AUTO=0 JULIA_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export OMP_NUM_THREADS=$threads OMP_DYNAMIC=FALSE
export OMP_PLACES=cores OMP_PROC_BIND=close OMP_WAIT_POLICY=PASSIVE
export FITZPATRICK_GENERATOR="$operations/o5_fitzpatrick_generator.jl"
export FITZPATRICK_SHIM="$operations/libfuzzified_vecprod_balanced.so"
export FUZZIFIED_VEC_KERNEL=grouped-atomic
export FUZZIFIED_VEC_GROUP_SIZE=$group_size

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
