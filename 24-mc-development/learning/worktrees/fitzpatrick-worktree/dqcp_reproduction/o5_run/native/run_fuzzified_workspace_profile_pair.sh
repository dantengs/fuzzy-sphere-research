#!/usr/bin/env bash
set -euo pipefail

# PROJECT_DIR OPERATIONS_DIR RESULT_DIR NM THREADS
[[ $# == 5 ]]
project=$(realpath -e -- "$1")
operations=$(realpath -e -- "$2")
result_dir=$(realpath -e -- "$3")
nm=$4
threads=$5
[[ "${SLURM_NTASKS:-0}" -eq 2 ]]
[[ "${SLURM_CPUS_PER_TASK:-0}" -eq "$threads" ]]

case "${SLURM_PROCID:-}" in
  0) sector=00m ;;
  1) sector=10p ;;
  *) echo "workspace profile needs ranks 0 and 1" >&2; exit 2 ;;
esac

source /etc/profile.d/modules.sh
module purge
module load julia/1.11.7
export JULIA_DEPOT_PATH=/scratch/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot
export JULIA_PKG_PRECOMPILE_AUTO=0 JULIA_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export OMP_NUM_THREADS=$threads OMP_DYNAMIC=FALSE
export OMP_PLACES=cores OMP_PROC_BIND=close OMP_WAIT_POLICY=PASSIVE

exec /usr/bin/time -v -o "$result_dir/time.${sector}.txt" \
  julia --compiled-modules=no --startup-file=no --threads=1 \
  --project="$project" "$operations/profile_fuzzified_workspace.jl" \
  "$nm" "$sector" "$threads" "$operations/libfuzzified_vecprod_balanced.so"
