#!/usr/bin/env bash
set -euo pipefail

# PROJECT_DIR OPERATIONS_DIR RESULT_DIR THREADS [NSTATES]
[[ $# == 4 || $# == 5 ]]
project=$(realpath -e -- "$1")
operations=$(realpath -e -- "$2")
result_dir=$(realpath -e -- "$3")
threads=$4
nstates=${5:-96}
[[ "${SLURM_NTASKS:-0}" -eq 6 ]]
[[ "${SLURM_CPUS_PER_TASK:-0}" -eq "$threads" ]]
[[ "$nstates" == 96 || "$nstates" == 112 || "$nstates" == 128 ]]

case "${SLURM_PROCID:-}" in
  0) nm=6; kernel=baseline ;;
  1) nm=6; kernel=balanced ;;
  2) nm=6; kernel=atomic-split ;;
  3) nm=7; kernel=baseline ;;
  4) nm=7; kernel=balanced ;;
  5) nm=7; kernel=atomic-split ;;
  *) echo "sextet needs Slurm ranks 0 through 5" >&2; exit 2 ;;
esac

case_root="$result_dir/n${nm}-${kernel}"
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
if [[ "$kernel" == baseline ]]; then
  export FITZPATRICK_SHIM=
  unset FUZZIFIED_VEC_KERNEL || true
else
  export FITZPATRICK_SHIM="$operations/libfuzzified_vecprod_balanced.so"
  if [[ "$kernel" == atomic-split ]]; then
    export FUZZIFIED_VEC_KERNEL=atomic-split
  else
    export FUZZIFIED_VEC_KERNEL=balanced-private
  fi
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
  --outdir="$case_root/sector" --stage=sectors --sector-select=00m
