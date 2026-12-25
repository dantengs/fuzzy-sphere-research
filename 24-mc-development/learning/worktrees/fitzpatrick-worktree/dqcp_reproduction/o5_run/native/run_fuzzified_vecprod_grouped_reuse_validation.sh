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
[[ "${SLURM_NTASKS:-0}" -eq 1 ]]
[[ "${SLURM_CPUS_PER_TASK:-0}" -eq "$threads" ]]
[[ "${SLURM_JOB_NUM_NODES:-0}" -eq 1 ]]
[[ "${SLURM_THREADS_PER_CORE:-0}" -eq 1 ]]
[[ "$nm" -ge 6 && "$nm" -le 10 ]]
[[ "$threads" -ge 1 && "$group_size" -ge 1 ]]

source /etc/profile.d/modules.sh
module purge
module load julia/1.11.7
export JULIA_DEPOT_PATH=/scratch/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot
export JULIA_PKG_PRECOMPILE_AUTO=0 JULIA_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export OMP_NUM_THREADS=$threads OMP_DYNAMIC=FALSE
export OMP_PLACES=cores OMP_PROC_BIND=close OMP_WAIT_POLICY=PASSIVE
export FUZZIFIED_VEC_VALIDATE_CSC=1

time_prefix=()
if [[ -x /usr/bin/time ]]; then
  time_prefix=(/usr/bin/time -v -o "$result_dir/time.grouped-reuse-g${group_size}.txt")
fi
exec "${time_prefix[@]}" julia --compiled-modules=no --startup-file=no --threads=1 \
  --project="$project" "$operations/benchmark_fuzzified_vecprod.jl" \
  --nm="$nm" --sector="$sector" --threads="$threads" \
  --kernel=grouped-reuse --group-size="$group_size" \
  --shim="$operations/libfuzzified_vecprod_balanced.so" \
  --warmup="$warmup" --repeats=1 --reference-repeats="$repeats" \
  --validate=true
