#!/usr/bin/env bash
set -euo pipefail

# PROJECT_DIR OPERATIONS_DIR RESULT_DIR SECTOR THREADS WARMUP PAIRED_REPEATS
[[ $# == 7 ]]
project=$(realpath -e -- "$1")
operations=$(realpath -e -- "$2")
result_dir=$(realpath -e -- "$3")
sector=$4
threads=$5
warmup=$6
repeats=$7
[[ "${SLURM_NTASKS:-0}" -eq 1 ]]
[[ "${SLURM_CPUS_PER_TASK:-0}" -eq "$threads" ]]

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
  --project="$project" "$operations/benchmark_fuzzified_vecprod.jl" \
  --nm=10 --sector="$sector" --threads="$threads" --kernel=balanced \
  --shim="$operations/libfuzzified_vecprod_balanced.so" \
  --warmup="$warmup" --repeats="$repeats" \
  --reference-repeats="$repeats" --validate=true
