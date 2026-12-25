#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=16 --hint=nomultithread --mem=32G
#SBATCH --time=03:00:00
#SBATCH --job-name=stfig5_N5_10
#SBATCH --output=/nfs/work/researcher/Tcc_v0.0.1_20261011/review/st_supp_20261025/stfig5_N5_10-%j.out
# S/T/J + Fig.5 supplement, merged_compute_plan_20261025_v2 MAIN: 100 (N,g) point bundles, 425 reduced-sector solves
# (+5 auxiliary E0-only vacuum references), N = 5,7,8,9,10, stfig5_runner.jl, plan stfig5_plan_main_v2.tsv.
# Regression 2026-10-25: N5 g=0.5/0.9 and N7-9 g=0.9 reproduce E0/S/T/J/curlJ/stress of the existing checkpoints to
# <= 1e-13; N10 g=0.9 E0 matches Fig.3.  Supersedes st_supp_N5_10.sbatch (S/T/J only, never submitted).
# Independent output root results/stfig5_20261025/N*; points already present are skipped.
set -uo pipefail
B=/nfs/work/researcher/Tcc_v0.0.1_20261011; R=$B/review/st_supp_20261025; O=$B/results/stfig5_20261025
P=$R/stfig5_plan_main_v2.tsv
source $B/env.sh
export TCC_GIT_COMMIT="$(cat $B/code_v027/COMMIT)" OPENBLAS_NUM_THREADS=1
T=""; test -x /usr/bin/time && T="/usr/bin/time -v"
echo "STF_JOB_START $(date -Is) $(hostname) runner_sha=$(sha256sum $R/stfig5_runner.jl | cut -c1-16) plan_sha=$(sha256sum $P | cut -c1-16)"
fail=0
for n in 5 7 8 9 10; do
    echo "STF_N_START N=$n $(date -Is)"
    $T $JULIA --startup-file=no --project=$TCC_PROJECT --threads=16 $R/stfig5_runner.jl $n $O/N$n $P 2>&1 | grep --line-buffered -vE "^\[ Info"
    rc=${PIPESTATUS[0]}
    echo "STF_N_END N=$n rc=$rc $(date -Is)"
    [ $rc = 0 ] || fail=1
done
[ $fail = 0 ] && echo STF_JOB_DONE $(date -Is) || { echo STF_JOB_FAIL $(date -Is); exit 1; }
