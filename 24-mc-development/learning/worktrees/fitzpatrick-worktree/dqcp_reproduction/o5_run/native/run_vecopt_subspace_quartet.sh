#!/usr/bin/env bash
set -euo pipefail

# PROJECT_DIR OPERATIONS_DIR RESULT_DIR [NSTATES [OUTPUT_DIR [COMPARE_NSTATES]]]
[[ $# -ge 3 && $# -le 6 ]]
project=$(realpath -e -- "$1")
operations=$(realpath -e -- "$2")
result_dir=$(realpath -e -- "$3")
nstates=${4:-96}
output_dir=${5:-$result_dir}
output_dir=$(realpath -e -- "$output_dir")
compare_nstates=${6:-$nstates}
[[ "${SLURM_NTASKS:-0}" -eq 4 ]]
[[ "$nstates" == 96 || "$nstates" == 112 || "$nstates" == 128 ]]
[[ "$compare_nstates" -ge 2 && "$compare_nstates" -le "$nstates" ]]

case "${SLURM_PROCID:-}" in
  0) nm=6; kernel=balanced ;;
  1) nm=6; kernel=atomic-split ;;
  2) nm=7; kernel=balanced ;;
  3) nm=7; kernel=atomic-split ;;
  *) echo "quartet needs Slurm ranks 0 through 3" >&2; exit 2 ;;
esac

source /etc/profile.d/modules.sh
module purge
module load julia/1.11.7
export JULIA_DEPOT_PATH=/scratch/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot
export JULIA_PKG_PRECOMPILE_AUTO=0 JULIA_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE
export FITZPATRICK_GENERATOR="$operations/o5_fitzpatrick_generator.jl"
reference="$result_dir/n${nm}-baseline/cache"
candidate="$result_dir/n${nm}-${kernel}/cache"
output="$output_dir/compare-n${nm}-${kernel}.toml"

exec julia --compiled-modules=no --startup-file=no --threads=1 \
  --project="$project" "$operations/compare_fitzpatrick_n67_cache_subspaces.jl" \
  "$reference" "$candidate" "$nm" "$output" "$nstates" "$nstates" \
  "$compare_nstates"
