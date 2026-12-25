#!/usr/bin/env bash
set -euo pipefail

# PROJECT_DIR OPERATIONS_DIR RESULT_DIR
[[ $# == 3 ]]
project=$(realpath -e -- "$1")
operations=$(realpath -e -- "$2")
result_dir=$(realpath -e -- "$3")

for threads in 24 32 48; do
  tier="$result_dir/c${threads}"
  mkdir -- "$tier"
  srun --exclusive --exact --nodes=1 --ntasks=2 --cpus-per-task="$threads" \
    --threads-per-core=1 --cpu-bind=cores \
    "$operations/run_fuzzified_vecprod_clean_pair.sh" \
    "$project" "$operations" "$tier" 8 10p "$threads" 8 31 \
    >"$tier/step.out" 2>"$tier/step.err"
done
