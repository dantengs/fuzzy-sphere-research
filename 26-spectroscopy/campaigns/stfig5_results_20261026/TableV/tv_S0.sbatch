#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=112 --hint=nomultithread --mem=180G
#SBATCH --time=1-12:00:00
#SBATCH --job-name=tv_S0
#SBATCH --output=/nfs/work/researcher/Tcc_v0.0.1_20261011/review/tableV_20261026/logs/%x-%j.out
# Table V on epyc7j13-256-0 (112 of 128 cores; the remaining 16 cores / 64G are for T05b V1 5650):
#   phase 1, concurrently: R1 = N6-10 (16 cores, 30G) and R2 = N11 (96 cores, 140G), no queue;
#   phase 2: the N12-L work queue (L2 items, then L1 items) with all 112 cores.
# Submit with  sbatch --nodelist=epyc7j13-256-0 tv_S0.sbatch
set -uo pipefail
B=/nfs/work/researcher/Tcc_v0.0.1_20261011; R=$B/review/tableV_20261026; O=$B/results/tableV_20261026; RUN=$R/stfig5_runner_v3.jl
source $B/env.sh
export TCC_GIT_COMMIT="$(cat $B/code_v027/COMMIT)" OPENBLAS_NUM_THREADS=1 STF_TAG=$SLURM_JOB_ID
T=""; test -x /usr/bin/time && T="/usr/bin/time -v"
J="$JULIA --startup-file=no --project=$TCC_PROJECT"
echo "TV_JOB_START $(date -Is) $(hostname) job=$SLURM_JOB_ID runner_sha=$(sha256sum $RUN | cut -c1-16)"
( for n in 6 7 8 9 10; do
      echo "TV_R1_N_START N=$n $(date -Is)"
      srun --ntasks=1 --exact --cpus-per-task=16 --mem=30G $T $J --threads=16 $RUN $n $R/tv_plan_R1_N6_N10.tsv=$O/N$n 2>&1 \
          | grep --line-buffered -vE "^\[ Info" | sed -u "s/^/[R1] /"
      echo "TV_R1_N_END N=$n rc=${PIPESTATUS[0]} $(date -Is)"
  done ) &
p1=$!
( echo "TV_R2_START $(date -Is)"
  srun --ntasks=1 --exact --cpus-per-task=96 --mem=140G $T $J --threads=96 $RUN 11 $R/tv_plan_R2_N11.tsv=$O/N11 2>&1 \
      | grep --line-buffered -vE "^\[ Info" | sed -u "s/^/[R2] /"
  echo "TV_R2_END rc=${PIPESTATUS[0]} $(date -Is)" ) &
p2=$!
wait $p1 $p2
echo "TV_PHASE1_DONE $(date -Is)"
export STF_SEGCKPT=/nfs/work/researcher/Zhou_v005_ParallelTune_20261006/inputs/N12/segment_spaces.ckpt STF_CLAIM=$O/claims/round1 STF_ORDER=plan
srun --ntasks=1 --cpus-per-task=112 $T $J --threads=112 $RUN 12 $R/tv_plan_N12_L2.tsv=$O/N12_L2 $R/tv_plan_N12_L1.tsv=$O/N12_L1 2>&1 \
    | grep --line-buffered -vE "^\[ Info" | sed -u "s/^/[N12L] /"
rc=${PIPESTATUS[0]}
[ $rc = 0 ] && echo TV_JOB_DONE $(date -Is) || { echo TV_JOB_FAIL $(date -Is) rc=$rc; exit 1; }
