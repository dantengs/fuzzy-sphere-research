#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=128 --hint=nomultithread --mem=175G
#SBATCH --distribution=block:block
#SBATCH --time=06:00:00
#SBATCH --job-name=t05b_V3
#SBATCH --output=/nfs/work/researcher/Tcc_v0.0.1_20261011/review/t05b_20261026/logs/%x-%j.out
# T05b V3: N11 at g = 0.8, 0.9, g* = 0.9753477137817606, 1.0, all sectors, one basis (fresh build).  Linked to the
# stfig5 N11 chain through identical energies at g = 0.8 and 1.0.  One epyc socket (128 cores, 175G, local NUMA).
# Submit with  sbatch --nodelist=example-node-384-1 t05b_V3.sbatch  (after V4-L, so that it lands on socket1)
set -uo pipefail
B=/nfs/work/researcher/Tcc_v0.0.1_20261011; R=$B/review/t05b_20261026; O=$B/results/stfig5_T05b_20261026
RUN=$B/review/st_supp_20261025/stfig5_runner_v2.jl
source $B/env.sh; source $B/review/st_supp_20261025/numa_guard.sh
export TCC_GIT_COMMIT="$(cat $B/code_v027/COMMIT)" OPENBLAS_NUM_THREADS=1 STF_TAG=$SLURM_JOB_ID
T=""; test -x /usr/bin/time && T="/usr/bin/time -v"
echo "T05B_JOB_START $(date -Is) $(hostname) job=$SLURM_JOB_ID runner_sha=$(sha256sum $RUN | cut -c1-16)"
numa_guard || { echo "T05B_NUMA_FAIL allocation spans more than one NUMA node -- not computing"; exit 3; }
srun --ntasks=1 --cpus-per-task=128 --hint=nomultithread --mem-bind=verbose,local \
     $T $JULIA --startup-file=no --project=$TCC_PROJECT --threads=128 $RUN 11 $R/t05b_plan_V3_N11.tsv=$O/N11loc 2>&1 \
     | grep --line-buffered -vE "^\[ Info"
rc=${PIPESTATUS[0]}
[ $rc = 0 ] && echo T05B_JOB_DONE $(date -Is) || { echo T05B_JOB_FAIL $(date -Is) rc=$rc; exit 1; }
