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
[[ "${SLURM_NTASKS:-0}" -eq 6 ]]
[[ "${SLURM_CPUS_PER_TASK:-0}" -eq "$threads" ]]

case "${SLURM_PROCID:-}" in
  0) mode=probe; sector=10p; kernel=baseline ;;
  1) mode=probe; sector=10p; kernel=balanced ;;
  2) mode=probe; sector=00m; kernel=baseline ;;
  3) mode=probe; sector=00m; kernel=balanced ;;
  4) mode=basis; sector=10p; kernel=basis ;;
  5) mode=basis; sector=00m; kernel=basis ;;
  *) echo "N9 gate needs Slurm ranks 0 through 5" >&2; exit 2 ;;
esac

source /etc/profile.d/modules.sh
module purge
module load julia/1.11.7
export JULIA_DEPOT_PATH=/scratch/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot
export JULIA_PKG_PRECOMPILE_AUTO=0 JULIA_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export OMP_NUM_THREADS=$threads OMP_DYNAMIC=FALSE
export OMP_PLACES=cores OMP_PROC_BIND=close OMP_WAIT_POLICY=PASSIVE

if [[ "$mode" == basis ]]; then
  exec /usr/bin/time -v -o "$result_dir/time.basis-${sector}.txt" \
    julia --compiled-modules=no --startup-file=no --threads=1 \
    --project="$project" "$operations/validate_fuzzified_basis_shim.jl" \
    9 "$sector" "$threads" "$operations/libfuzzified_vecprod_balanced.so"
fi

shim_args=()
if [[ "$kernel" == balanced ]]; then
  shim_args+=(--shim="$operations/libfuzzified_vecprod_balanced.so")
fi
exec /usr/bin/time -v -o "$result_dir/time.${sector}-${kernel}.txt" \
  julia --compiled-modules=no --startup-file=no --threads=1 \
  --project="$project" "$operations/benchmark_fuzzified_vecprod.jl" \
  --nm=9 --sector="$sector" --threads="$threads" --kernel="$kernel" \
  "${shim_args[@]}" --warmup="$warmup" --repeats="$repeats" \
  --validate=false
