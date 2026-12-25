#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=256 --hint=nomultithread
#SBATCH --exclusive --mem=0
#SBATCH --distribution=block:block
#SBATCH --time=1-00:00:00
#SBATCH --job-name=stf_N12B_epyc
#SBATCH --output=/nfs/work/researcher/Tcc_v0.0.1_20261011/review/st_supp_20261025/logs/%x-%j.out
# Replacement capacity for the N12-B queue after xeon8474c-512-0 dropped out (rebooted 2026-10-25 23:57, X0 5577
# cancelled).  Starts on an epyc node once both of its N12-L jobs have ended (afterany dependency), takes the whole
# node (all memory, ~367 GiB), runs 128 threads on socket0 (one hw thread per core) and lets memory fall back to
# the other socket instead of OOM: an N12-B point may need ~130-180 GB, close to one socket's ~188 GB.
# Submit with  sbatch --nodelist=<node> --dependency=afterany:<L job>:<L job> -J stf_EB1 stf_N12B_epyc.sbatch
set -uo pipefail
B=/nfs/work/researcher/Tcc_v0.0.1_20261011; R=$B/review/st_supp_20261025; O=$B/results/stfig5_20261025
source $B/env.sh; source $R/numa_guard.sh
export TCC_GIT_COMMIT="$(cat $B/code_v027/COMMIT)" OPENBLAS_NUM_THREADS=1
export STF_SEGCKPT=/nfs/work/researcher/Zhou_v005_ParallelTune_20261006/inputs/N12/segment_spaces.ckpt
export STF_CLAIM=$O/claims/round1 STF_TAG=$SLURM_JOB_ID
T=""; test -x /usr/bin/time && T="/usr/bin/time -v"
echo "STF_JOB_START $(date -Is) $(hostname) job=$SLURM_JOB_ID name=$SLURM_JOB_NAME runner_sha=$(sha256sum $R/stfig5_runner_v2.jl | cut -c1-16)"
left=$(ls $O/N12_B/points 2>/dev/null | wc -l); echo "STF_N12B_DONE_BEFORE_START points=$left/20"
srun --ntasks=1 --cpus-per-task=128 --hint=nomultithread --distribution=block:block --mem-bind=verbose,none \
     bash -c "source $R/numa_guard.sh; numa_guard; exec $T $JULIA --startup-file=no --project=$TCC_PROJECT --threads=128 \
              $R/stfig5_runner_v2.jl 12 $R/stfig5_plan_opt_N12_B_v2.tsv=$O/N12_B" 2>&1 | grep --line-buffered -vE "^\[ Info"
rc=${PIPESTATUS[0]}
[ $rc = 0 ] && echo STF_JOB_DONE $(date -Is) || { echo STF_JOB_FAIL $(date -Is) rc=$rc; exit 1; }
