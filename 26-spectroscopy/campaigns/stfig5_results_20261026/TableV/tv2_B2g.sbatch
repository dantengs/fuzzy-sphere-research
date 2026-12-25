#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=256 --hint=nomultithread
#SBATCH --exclusive --mem=0
#SBATCH --distribution=block:block
#SBATCH --time=08:00:00
#SBATCH --job-name=tv2_B2g
#SBATCH --output=/nfs/work/researcher/Tcc_v0.0.1_20261011/review/tableV_20261026/logs/%x-%j.out
# N12 g* = 1.0092383457693275 anchor for dJ: A0 + B2 on a whole epyc9755 node (B2 points peaked at 182-198 GiB),
# 128 threads on socket0, memory local-first with fallback.
# Submit with  sbatch --nodelist=example-node-384-3 tv2_B2g.sbatch
set -uo pipefail
B=/nfs/work/researcher/Tcc_v0.0.1_20261011; R=$B/review/tableV_20261026; O=$B/results/tableV_20261026; RUN=$R/stfig5_runner_v3.jl
source $B/env.sh
export TCC_GIT_COMMIT="$(cat $B/code_v027/COMMIT)" OPENBLAS_NUM_THREADS=1 STF_TAG=$SLURM_JOB_ID
export STF_SEGCKPT=/nfs/work/researcher/Zhou_v005_ParallelTune_20261006/inputs/N12/segment_spaces.ckpt
T=""; test -x /usr/bin/time && T="/usr/bin/time -v"
echo "TV_JOB_START $(date -Is) $(hostname) job=$SLURM_JOB_ID runner_sha=$(sha256sum $RUN | cut -c1-16)"
srun --ntasks=1 --cpus-per-task=128 --hint=nomultithread --distribution=block:block --mem-bind=verbose,none \
     bash -c "source $B/review/st_supp_20261025/numa_guard.sh; numa_guard; exec $T $JULIA --startup-file=no --project=$TCC_PROJECT \
              --threads=128 $RUN 12 $R/tv2_plan_gstar_N12_B2.tsv=$O/gstar/N12_B2" 2>&1 | grep --line-buffered -vE "^\[ Info"
rc=${PIPESTATUS[0]}
[ $rc = 0 ] && echo TV_JOB_DONE $(date -Is) || { echo TV_JOB_FAIL $(date -Is) rc=$rc; exit 1; }
