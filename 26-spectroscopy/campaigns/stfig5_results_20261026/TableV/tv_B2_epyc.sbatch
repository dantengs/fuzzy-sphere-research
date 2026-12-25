#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=256 --hint=nomultithread
#SBATCH --exclusive --mem=0
#SBATCH --distribution=block:block
#SBATCH --time=1-12:00:00
#SBATCH --job-name=tv_B2
#SBATCH --output=/nfs/work/researcher/Tcc_v0.0.1_20261011/review/tableV_20261026/logs/%x-%j.out
# Table V, N12 B2 (s0_s1_L2, D = 91.6M; target dJ): work queue tv_plan_N12_B2.tsv in plan order (g = 1 first = trial).
# Whole epyc9755 node (all memory, ~367 GiB; estimate ~280 GiB), 128 threads on socket0, memory local-first with
# fallback to socket1.  Only B2 here: building the L blocks as well would not fit.
# Submit with  sbatch --nodelist=<epyc9755 node> -J tv_B2a tv_B2_epyc.sbatch   (B2b: add --dependency=afterany:5647)
set -uo pipefail
B=/nfs/work/researcher/Tcc_v0.0.1_20261011; R=$B/review/tableV_20261026; O=$B/results/tableV_20261026; RUN=$R/stfig5_runner_v3.jl
source $B/env.sh; source $B/review/st_supp_20261025/numa_guard.sh
export TCC_GIT_COMMIT="$(cat $B/code_v027/COMMIT)" OPENBLAS_NUM_THREADS=1
export STF_SEGCKPT=/nfs/work/researcher/Zhou_v005_ParallelTune_20261006/inputs/N12/segment_spaces.ckpt
export STF_CLAIM=$O/claims/round1 STF_ORDER=plan STF_TAG=$SLURM_JOB_ID
T=""; test -x /usr/bin/time && T="/usr/bin/time -v"
echo "TV_JOB_START $(date -Is) $(hostname) job=$SLURM_JOB_ID name=$SLURM_JOB_NAME runner_sha=$(sha256sum $RUN | cut -c1-16)"
srun --ntasks=1 --cpus-per-task=128 --hint=nomultithread --distribution=block:block --mem-bind=verbose,none \
     bash -c "source $B/review/st_supp_20261025/numa_guard.sh; numa_guard; exec $T $JULIA --startup-file=no --project=$TCC_PROJECT \
              --threads=128 $RUN 12 $R/tv_plan_N12_B2.tsv=$O/N12_B2" 2>&1 | grep --line-buffered -vE "^\[ Info"
rc=${PIPESTATUS[0]}
[ $rc = 0 ] && echo TV_JOB_DONE $(date -Is) || { echo TV_JOB_FAIL $(date -Is) rc=$rc; exit 1; }
