#!/bin/bash
set -Eeuo pipefail
root=$1
cd -- "$root"
source /nfs/work/researcher/Tcc_v0.0.1_20261011/env.sh
export TCC_GIT_COMMIT
TCC_GIT_COMMIT=$(cat COMMIT)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONUTF8=1
tests=( "$root"/Tcc_v0.0.1/test/t18_*.jl )
test -f "${tests[0]}"
for t in "${tests[@]}"; do
    "$JULIA" --startup-file=no --project="$TCC_PROJECT" --threads="$SLURM_CPUS_PER_TASK" "$t"
done
mkdir -p -- "$root/test-output"
run_dir=$(mktemp -d "$root/test-output/regress.XXXXXX")
"$JULIA" --startup-file=no --project="$TCC_PROJECT" --threads="$SLURM_CPUS_PER_TASK" "$root/Tcc_v0.0.1/test/t14_v028.jl" 5 "$run_dir/t14"
"$JULIA" --startup-file=no --project="$TCC_PROJECT" --threads="$SLURM_CPUS_PER_TASK" "$root/Tcc_v0.0.1/test/t15_stageb_restart.jl" 5 "$run_dir/t15"
printf 'REPAIR_REGRESSION_PASS %s\n' "$TCC_GIT_COMMIT"
