#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=128 --hint=nomultithread --mem=175G
#SBATCH --distribution=block:block
#SBATCH --time=08:00:00
#SBATCH --job-name=t05b_V4L
#SBATCH --output=/nfs/work/researcher/Tcc_v0.0.1_20261011/review/t05b_20261026/logs/%x-%j.out
# T05b V4-L: N12 g* = 1.0092383457693275, sectors A0 + L1m + L2p + L2m, same segment checkpoint (same basis) as the
# stfig5 N12 runs.  One epyc socket (128 cores, 175G, local NUMA; N12-L points peaked at 97-115 GiB).
# Submit with  sbatch --nodelist=example-node-384-1 t05b_V4L.sbatch  (before V3, so that it lands on socket0)
set -uo pipefail
B=/nfs/work/researcher/Tcc_v0.0.1_20261011; R=$B/review/t05b_20261026; O=$B/results/stfig5_T05b_20261026
RUN=$B/review/st_supp_20261025/stfig5_runner_v2.jl
source $B/env.sh; source $B/review/st_supp_20261025/numa_guard.sh
export TCC_GIT_COMMIT="$(cat $B/code_v027/COMMIT)" OPENBLAS_NUM_THREADS=1 STF_TAG=$SLURM_JOB_ID
export STF_SEGCKPT=/nfs/work/researcher/Zhou_v005_ParallelTune_20261006/inputs/N12/segment_spaces.ckpt
T=""; test -x /usr/bin/time && T="/usr/bin/time -v"
echo "T05B_JOB_START $(date -Is) $(hostname) job=$SLURM_JOB_ID runner_sha=$(sha256sum $RUN | cut -c1-16)"
numa_guard || { echo "T05B_NUMA_FAIL allocation spans more than one NUMA node -- not computing"; exit 3; }
srun --ntasks=1 --cpus-per-task=128 --hint=nomultithread --mem-bind=verbose,local \
     $T $JULIA --startup-file=no --project=$TCC_PROJECT --threads=128 $RUN 12 $R/t05b_plan_V4_N12_L.tsv=$O/N12g_L 2>&1 \
     | grep --line-buffered -vE "^\[ Info"
rc=${PIPESTATUS[0]}
[ $rc = 0 ] && echo T05B_JOB_DONE $(date -Is) || { echo T05B_JOB_FAIL $(date -Is) rc=$rc; exit 1; }
