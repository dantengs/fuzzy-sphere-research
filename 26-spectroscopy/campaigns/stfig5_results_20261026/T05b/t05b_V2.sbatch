#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=32 --hint=nomultithread --mem=48G
#SBATCH --time=04:00:00
#SBATCH --job-name=t05b_V2
#SBATCH --output=/nfs/work/researcher/Tcc_v0.0.1_20261011/review/t05b_20261026/logs/%x-%j.out
# T05b V2: N5-10 (incl. N6) re-solved on the full 20-point grid with every sector (the previously reused sectors too)
# plus each N's g* point, one process per N (one basis per N); then overlap_chain over that root.
# Submit with  sbatch --nodelist=xeon8474c-512-1 t05b_V2.sbatch
set -uo pipefail
B=/nfs/work/researcher/Tcc_v0.0.1_20261011; R=$B/review/t05b_20261026; O=$B/results/stfig5_T05b_20261026
RUN=$B/review/st_supp_20261025/stfig5_runner_v2.jl
source $B/env.sh
export TCC_GIT_COMMIT="$(cat $B/code_v027/COMMIT)" OPENBLAS_NUM_THREADS=1 STF_TAG=$SLURM_JOB_ID
T=""; test -x /usr/bin/time && T="/usr/bin/time -v"
echo "T05B_JOB_START $(date -Is) $(hostname) job=$SLURM_JOB_ID runner_sha=$(sha256sum $RUN | cut -c1-16) ovl_sha=$(sha256sum $R/overlap_chain.jl | cut -c1-16)"
fail=0
for n in 5 6 7 8 9 10; do
    echo "T05B_N_START N=$n $(date -Is)"
    $T $JULIA --startup-file=no --project=$TCC_PROJECT --threads=32 $RUN $n $R/t05b_plan_V2_N5_10.tsv=$O/N$n 2>&1 | grep --line-buffered -vE "^\[ Info"
    rc=${PIPESTATUS[0]}; [ $rc = 0 ] || fail=1
    OPENBLAS_NUM_THREADS=8 $JULIA --startup-file=no --threads=8 $R/overlap_chain.jl $n $O/overlaps/ovl_N$n.csv $O/N$n 2>&1 | grep -E "OVL_(START|DONE)|ERROR"
    [ ${PIPESTATUS[0]} = 0 ] || fail=1
    echo "T05B_N_END N=$n rc=$rc $(date -Is)"
done
[ $fail = 0 ] && echo T05B_JOB_DONE $(date -Is) || { echo T05B_JOB_FAIL $(date -Is); exit 1; }
