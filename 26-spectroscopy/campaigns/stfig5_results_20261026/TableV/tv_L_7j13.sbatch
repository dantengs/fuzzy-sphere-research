#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=128 --hint=nomultithread
#SBATCH --exclusive --mem=0
#SBATCH --time=1-12:00:00
#SBATCH --job-name=tv_L
#SBATCH --output=/nfs/work/researcher/Tcc_v0.0.1_20261011/review/tableV_20261026/logs/%x-%j.out
# Table V, N12-L work queue on a whole epyc7j13 node (128 cores, ~247 GiB; N12-L items peak ~100-125 GiB):
# L2 items (A0 + L2p + L2m at g = 0.3, 3, 10) first, then L1 items (A0 + L1p [+ L1m, L0m]), plan order.
# Submit with  sbatch --nodelist=epyc7j13-256-1 -J tv_L1 tv_L_7j13.sbatch   (and epyc7j13-256-2 / tv_L2)
set -uo pipefail
B=/nfs/work/researcher/Tcc_v0.0.1_20261011; R=$B/review/tableV_20261026; O=$B/results/tableV_20261026; RUN=$R/stfig5_runner_v3.jl
source $B/env.sh
export TCC_GIT_COMMIT="$(cat $B/code_v027/COMMIT)" OPENBLAS_NUM_THREADS=1
export STF_SEGCKPT=/nfs/work/researcher/Zhou_v005_ParallelTune_20261006/inputs/N12/segment_spaces.ckpt
export STF_CLAIM=$O/claims/round1 STF_ORDER=plan STF_TAG=$SLURM_JOB_ID
T=""; test -x /usr/bin/time && T="/usr/bin/time -v"
echo "TV_JOB_START $(date -Is) $(hostname) job=$SLURM_JOB_ID name=$SLURM_JOB_NAME runner_sha=$(sha256sum $RUN | cut -c1-16)"
$T $JULIA --startup-file=no --project=$TCC_PROJECT --threads=128 $RUN 12 $R/tv_plan_N12_L2.tsv=$O/N12_L2 $R/tv_plan_N12_L1.tsv=$O/N12_L1 2>&1 \
    | grep --line-buffered -vE "^\[ Info"
rc=${PIPESTATUS[0]}
[ $rc = 0 ] && echo TV_JOB_DONE $(date -Is) || { echo TV_JOB_FAIL $(date -Is) rc=$rc; exit 1; }
