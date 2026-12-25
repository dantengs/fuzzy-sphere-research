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
[[ "${SLURM_NTASKS:-0}" -eq 2 ]]
[[ "$group_size" -ge 1 ]]
[[ "$nstates" == 112 || "$nstates" == 128 ]]
[[ "$compare_nstates" -ge 2 && "$compare_nstates" -le "$nstates" ]]

case "${SLURM_PROCID:-}" in
  0) nm=6 ;;
  1) nm=7 ;;
  *) echo "grouped subspace pair needs Slurm ranks 0 and 1" >&2; exit 2 ;;
esac

source /etc/profile.d/modules.sh
module purge
module load julia/1.11.7
export JULIA_DEPOT_PATH=/scratch/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot
export JULIA_PKG_PRECOMPILE_AUTO=0 JULIA_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE
export FITZPATRICK_GENERATOR="$operations/o5_fitzpatrick_generator.jl"

reference="$reference_dir/n${nm}-baseline/cache"
candidate="$candidate_dir/n${nm}-grouped-atomic-g${group_size}/cache"
output="$output_dir/compare-n${nm}-grouped-atomic-g${group_size}.toml"
exec julia --compiled-modules=no --startup-file=no --threads=1 \
  --project="$project" "$operations/compare_fitzpatrick_n67_cache_subspaces.jl" \
  "$reference" "$candidate" "$nm" "$output" "$nstates" "$nstates" \
  "$compare_nstates" \
  >"$output_dir/compare-n${nm}-grouped-atomic-g${group_size}.out" \
  2>"$output_dir/compare-n${nm}-grouped-atomic-g${group_size}.err"
