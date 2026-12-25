#!/usr/bin/env bash
set -euo pipefail

# PROJECT_DIR OPERATIONS_DIR RESULT_DIR
[[ $# == 3 ]]
project=$(realpath -e -- "$1")
operations=$(realpath -e -- "$2")
result_dir=$(realpath -e -- "$3")
mkdir -- "$result_dir/n8-clean" "$result_dir/n8-basis" "$result_dir/n67-full"

declare -a pids=()
srun --exclusive --exact --nodes=1 --ntasks=3 --cpus-per-task=24 \
  --threads-per-core=1 --cpu-bind=cores \
  "$operations/run_fuzzified_vecprod_clean_triplet.sh" \
  "$project" "$operations" "$result_dir/n8-clean" 8 10p 24 8 31 \
  >"$result_dir/n8-clean/step.out" 2>"$result_dir/n8-clean/step.err" &
pids+=("$!")

srun --exclusive --exact --nodes=1 --ntasks=1 --cpus-per-task=24 \
  --threads-per-core=1 --cpu-bind=cores \
  "$operations/run_fuzzified_basis_validation.sh" \
  "$project" "$operations" "$result_dir/n8-basis" 8 10p 24 \
  >"$result_dir/n8-basis/step.out" 2>"$result_dir/n8-basis/step.err" &
pids+=("$!")

srun --exclusive --exact --nodes=1 --ntasks=6 --cpus-per-task=16 \
  --threads-per-core=1 --cpu-bind=cores \
  "$operations/run_fitzpatrick_vecopt_sextet.sh" \
  "$project" "$operations" "$result_dir/n67-full" 16 \
  >"$result_dir/n67-full/step.out" 2>"$result_dir/n67-full/step.err" &
pids+=("$!")

status=0
for pid in "${pids[@]}"; do
  wait "$pid" || status=$?
done
exit "$status"
