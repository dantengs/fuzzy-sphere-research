#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=128 --hint=nomultithread --mem=175G
#SBATCH --distribution=block:block
#SBATCH --time=12:00:00
#SBATCH --job-name=tv2_L
#SBATCH --output=/nfs/work/researcher/Tcc_v0.0.1_20261011/review/tableV_20261026/logs/%x-%j.out
# Table V tail on one epyc9755 socket (128 cores, 175G, local NUMA): the still unclaimed N12-L items (shared claim
# directory with tv_S0 / tv_L1 / tv_L2), then the N12 g* anchor L part (A0 + L0m + L1p).
# Submit with  sbatch --nodelist=example-node-384-1 -J tv2_La tv2_L_9755.sbatch   (twice: socket0 job first)
set -uo pipefail
B=/nfs/work/researcher/Tcc_v0.0.1_20261011; R=$B/review/tableV_20261026; O=$B/results/tableV_20261026; RUN=$R/stfig5_runner_v3.jl
source $B/env.sh; source $B/review/st_supp_20261025/numa_guard.sh
export TCC_GIT_COMMIT="$(cat $B/code_v027/COMMIT)" OPENBLAS_NUM_THREADS=1
export STF_SEGCKPT=/nfs/work/researcher/Zhou_v005_ParallelTune_20261006/inputs/N12/segment_spaces.ckpt
export STF_CLAIM=$O/claims/round1 STF_ORDER=plan STF_TAG=$SLURM_JOB_ID
T=""; test -x /usr/bin/time && T="/usr/bin/time -v"
echo "TV_JOB_START $(date -Is) $(hostname) job=$SLURM_JOB_ID name=$SLURM_JOB_NAME runner_sha=$(sha256sum $RUN | cut -c1-16)"
numa_guard || { echo "TV_NUMA_FAIL allocation spans more than one NUMA node -- not computing"; exit 3; }
srun --ntasks=1 --cpus-per-task=128 --hint=nomultithread --mem-bind=verbose,local \
     $T $JULIA --startup-file=no --project=$TCC_PROJECT --threads=128 $RUN 12 \
     $R/tv_plan_N12_L2.tsv=$O/N12_L2 $R/tv_plan_N12_L1.tsv=$O/N12_L1 $R/tv2_plan_gstar_N12_L.tsv=$O/gstar/N12_L 2>&1 \
     | grep --line-buffered -vE "^\[ Info"
rc=${PIPESTATUS[0]}
[ $rc = 0 ] && echo TV_JOB_DONE $(date -Is) || { echo TV_JOB_FAIL $(date -Is) rc=$rc; exit 1; }
