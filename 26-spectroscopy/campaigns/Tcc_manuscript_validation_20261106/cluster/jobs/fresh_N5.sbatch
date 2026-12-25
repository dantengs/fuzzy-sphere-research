#!/bin/bash
set -Eeuo pipefail
root=$1
cd -- "$root"
source /nfs/work/researcher/Tcc_v0.0.1_20261011/env.sh
export TCC_GIT_COMMIT
TCC_GIT_COMMIT=$(cat COMMIT)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONUTF8=1
test ! -e results/main/N5/manifest.toml
/usr/bin/time -v "$JULIA" --startup-file=no --project="$TCC_PROJECT" --threads="$SLURM_CPUS_PER_TASK" "$root/Tcc_v0.0.1/bin/tcc.jl" "$root/config/N05_fresh.toml"
printf 'N5_FRESH_COMPLETE %s\n' "$TCC_GIT_COMMIT"
