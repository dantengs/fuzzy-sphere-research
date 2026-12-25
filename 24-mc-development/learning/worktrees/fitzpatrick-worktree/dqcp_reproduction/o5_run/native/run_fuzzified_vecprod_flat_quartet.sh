#!/usr/bin/env bash
set -euo pipefail

# PROJECT_DIR OPERATIONS_DIR RESULT_DIR THREADS WARMUP REPEATS
[[ $# == 6 ]]
project=$(realpath -e -- "$1")
operations=$(realpath -e -- "$2")
result_dir=$(realpath -e -- "$3")
threads=$4
warmup=$5
repeats=$6
[[ "${SLURM_NTASKS:-0}" -eq 4 ]]
[[ "${SLURM_CPUS_PER_TASK:-0}" -eq "$threads" ]]

case "${SLURM_PROCID:-}" in
  0) nm=6; kernel=balanced ;;
  1) nm=6; kernel=balanced-flat ;;
  2) nm=7; kernel=balanced ;;
  3) nm=7; kernel=balanced-flat ;;
  *) echo "flat quartet needs Slurm ranks 0 through 3" >&2; exit 2 ;;
esac

source /etc/profile.d/modules.sh
module purge
module load julia/1.11.7
export JULIA_DEPOT_PATH=/scratch/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot
export JULIA_PKG_PRECOMPILE_AUTO=0 JULIA_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export OMP_NUM_THREADS=$threads OMP_DYNAMIC=FALSE
export OMP_PLACES=cores OMP_PROC_BIND=close OMP_WAIT_POLICY=PASSIVE

time_prefix=()
if [[ -x /usr/bin/time ]]; then
  time_prefix=(/usr/bin/time -v -o "$result_dir/time.n${nm}.${kernel}.txt")
fi
exec "${time_prefix[@]}" julia --compiled-modules=no --startup-file=no --threads=1 \
  --project="$project" "$operations/benchmark_fuzzified_vecprod.jl" \
  --nm="$nm" --sector=00m --threads="$threads" --kernel="$kernel" \
  --shim="$operations/libfuzzified_vecprod_balanced.so" \
  --warmup="$warmup" --repeats="$repeats" --validate=true
