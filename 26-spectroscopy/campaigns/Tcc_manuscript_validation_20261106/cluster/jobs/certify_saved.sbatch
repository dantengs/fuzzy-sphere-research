#!/bin/bash
set -Eeuo pipefail
root=$1
cd -- "$root"
source /nfs/work/researcher/Tcc_v0.0.1_20261011/env.sh
export TCC_GIT_COMMIT
TCC_GIT_COMMIT=$(cat COMMIT)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONUTF8=1
n=$2
job_group=$3
shift 3
[[ "$n" =~ ^(5|6|7|8|9|10|11|12)$ ]]
[[ "$job_group" =~ ^[A-Za-z0-9_-]+$ ]]
if (( n <= 10 )); then
    run=/nfs/work/researcher/Tcc_v0.0.1_20261011/results/supp_v027_20261016/N$n
else
    run=/nfs/work/researcher/Tcc_v0.0.1_20261011/results/supp_v0116_20261012/N$n
fi
if (( $# == 0 )); then
    read -r -a blocks < "$root/config/N${n}_reused_blocks.txt"
else
    blocks=( "$@" )
fi
receipt="$root/receipts/N$n/$job_group"
test -r "$run/coverage_run.toml"
mkdir -p -- "$receipt"
/usr/bin/time -v "$JULIA" --startup-file=no --project="$TCC_PROJECT" --threads="$SLURM_CPUS_PER_TASK" "$root/Tcc_v0.0.1/bench/certify_targets.jl" "$run/coverage_run.toml" "$receipt" "${blocks[@]}"
printf 'SAVED_TARGETS_PASS N%s %s %s\n' "$n" "$job_group" "$TCC_GIT_COMMIT"
