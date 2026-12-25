#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=96 --hint=nomultithread
#SBATCH --exclusive --mem=0
#SBATCH --time=2-00:00:00
#SBATCH --job-name=stf_N12X
#SBATCH --output=/nfs/work/researcher/Tcc_v0.0.1_20261011/review/st_supp_20261025/logs/%x-%j.out
# Jobs X0 / X1 (xeon8474c-512-0 / -1): whole node, all memory, 96 threads, no NUMA binding (spans both sockets).
# N12-B work queue first (A + B/BC, 20 points), then the N12-L queue shared with the epyc jobs.
# Submit with  sbatch --nodelist=<node> -J stf_X0 stf_N12X.sbatch
set -uo pipefail
B=/nfs/work/researcher/Tcc_v0.0.1_20261011; R=$B/review/st_supp_20261025; O=$B/results/stfig5_20261025
source $B/env.sh
export TCC_GIT_COMMIT="$(cat $B/code_v027/COMMIT)" OPENBLAS_NUM_THREADS=1
export STF_SEGCKPT=/nfs/work/researcher/Zhou_v005_ParallelTune_20261006/inputs/N12/segment_spaces.ckpt
export STF_CLAIM=$O/claims/round1 STF_TAG=$SLURM_JOB_ID
T=""; test -x /usr/bin/time && T="/usr/bin/time -v"
echo "STF_JOB_START $(date -Is) $(hostname) job=$SLURM_JOB_ID name=$SLURM_JOB_NAME runner_sha=$(sha256sum $R/stfig5_runner_v2.jl | cut -c1-16)"
$T $JULIA --startup-file=no --project=$TCC_PROJECT --threads=96 $R/stfig5_runner_v2.jl 12 \
   $R/stfig5_plan_opt_N12_B_v2.tsv=$O/N12_B $R/stfig5_plan_opt_N12_L_v2.tsv=$O/N12_L 2>&1 | grep --line-buffered -vE "^\[ Info"
rc=${PIPESTATUS[0]}
[ $rc = 0 ] && echo STF_JOB_DONE $(date -Is) || { echo STF_JOB_FAIL $(date -Is) rc=$rc; exit 1; }
