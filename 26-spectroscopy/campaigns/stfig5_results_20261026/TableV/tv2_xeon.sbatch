#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=96 --hint=nomultithread
#SBATCH --exclusive --mem=0
#SBATCH --time=06:00:00
#SBATCH --job-name=tv2_xeon
#SBATCH --output=/nfs/work/researcher/Tcc_v0.0.1_20261011/review/tableV_20261026/logs/%x-%j.out
# Whole xeon8474c node, 96 threads: g* anchors of phi / dT / dJ for N5-11 (A0 + L0m + L1p + B2 at each g*), then the
# optional N5 column of Table V (7 couplings, 25 sector solves).  No queue (each N in its own process).
# Submit with  sbatch --nodelist=xeon8474c-512-1 tv2_xeon.sbatch
set -uo pipefail
B=/nfs/work/researcher/Tcc_v0.0.1_20261011; R=$B/review/tableV_20261026; O=$B/results/tableV_20261026; RUN=$R/stfig5_runner_v3.jl
source $B/env.sh
export TCC_GIT_COMMIT="$(cat $B/code_v027/COMMIT)" OPENBLAS_NUM_THREADS=1 STF_TAG=$SLURM_JOB_ID
T=""; test -x /usr/bin/time && T="/usr/bin/time -v"
J="$JULIA --startup-file=no --project=$TCC_PROJECT --threads=96 $RUN"
echo "TV_JOB_START $(date -Is) $(hostname) job=$SLURM_JOB_ID runner_sha=$(sha256sum $RUN | cut -c1-16)"
fail=0
for n in 5 6 7 8 9 10 11; do
    echo "TV_GSTAR_N_START N=$n $(date -Is)"
    $T $J $n $R/tv2_plan_gstar_N5_N11.tsv=$O/gstar/N$n 2>&1 | grep --line-buffered -vE "^\[ Info"
    rc=${PIPESTATUS[0]}; [ $rc = 0 ] || fail=1; echo "TV_GSTAR_N_END N=$n rc=$rc $(date -Is)"
done
echo "TV_N5_START $(date -Is)"
$T $J 5 $R/tv2_plan_N5.tsv=$O/N5 2>&1 | grep --line-buffered -vE "^\[ Info"
rc=${PIPESTATUS[0]}; [ $rc = 0 ] || fail=1; echo "TV_N5_END rc=$rc $(date -Is)"
[ $fail = 0 ] && echo TV_JOB_DONE $(date -Is) || { echo TV_JOB_FAIL $(date -Is); exit 1; }
