#!/bin/bash
# N=10 follow-up on existing vectors (no eigen solve). MODE=smoke|full; node, threads and memory on the sbatch line.
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --job-name=N10_fup
#SBATCH --chdir=/nfs/work/researcher/review/N10_followup_20261031
#SBATCH --output=/nfs/work/researcher/review/N10_followup_20261031/logs/n10fup-%j.out
set -euo pipefail
umask 027
: "${MODE:?set MODE}"
W=/nfs/work/researcher/review/N10_followup_20261031
B=/nfs/work/researcher/Tcc_v0.0.1_20261011
THR=${SLURM_CPUS_PER_TASK:?}
source "$B/env.sh"
export TCC_SOURCE_FILE="$B/code_v027/v027/Tcc_v0.0.1/src/Tcc.jl"
export OPENBLAS_NUM_THREADS=8 OMP_NUM_THREADS=1 JULIA_NUM_THREADS=$THR JULIA_PKG_PRECOMPILE_AUTO=0
cd "$W"
sha256sum -c FILES.sha256
OUT=$W/results/$MODE
echo "=== N10 follow-up $MODE job $SLURM_JOB_ID node $(hostname) threads $THR $(date +%F_%T)"
"$JULIA" --startup-file=no --project="$TCC_PROJECT" --threads=$THR n10_followup.jl "$MODE" q_list.tsv "$OUT"
test -f "$OUT/N10_FOLLOWUP_DONE"
echo "N10_FOLLOWUP_JOB_DONE $MODE $(date +%F_%T)"
