#!/usr/bin/env bash
set -euo pipefail

# PROJECT_DIR OPERATIONS_DIR RESULT_DIR THREADS NSTATES
[[ $# == 5 ]]
project=$(realpath -e -- "$1")
operations=$(realpath -e -- "$2")
result_dir=$(realpath -e -- "$3")
threads=$4
nstates=$5
[[ "$threads" -ge 1 ]]
[[ "$nstates" == 112 || "$nstates" == 128 ]]
mkdir -- "$result_dir/full"

srun --exclusive --exact --nodes=1 --ntasks=6 --cpus-per-task="$threads" \
  --threads-per-core=1 --cpu-bind=cores \
  "$operations/run_fitzpatrick_vecopt_sextet.sh" \
  "$project" "$operations" "$result_dir/full" "$threads" "$nstates" \
  >"$result_dir/full/step.out" 2>"$result_dir/full/step.err"

srun --exclusive --exact --nodes=1 --ntasks=4 --cpus-per-task=1 \
  --threads-per-core=1 --cpu-bind=cores \
  "$operations/run_vecopt_subspace_quartet.sh" \
  "$project" "$operations" "$result_dir/full" "$nstates" \
  >"$result_dir/compare.out" 2>"$result_dir/compare.err"
