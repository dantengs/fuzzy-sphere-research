#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=16 --hint=nomultithread --mem=32G
#SBATCH --time=02:00:00
#SBATCH --job-name=st_supp_N5_10
#SBATCH --output=/nfs/work/researcher/Tcc_v0.0.1_20261011/review/st_supp_20261025/st_supp_N5_10-%j.out
# S/T supplement (DQCP_vstmixing/ST_point_plan_20261025, 05_main list minus N5_g0p5 which already has E0/ES/ET/EJ in
# j5_v0115 regress_N5): 95 (N,g) points, N = 5,7,8,9,10, st_runner.jl (block A (0,0) L0 X+ -> E0,S,T; block B (0,1) L1 -> J;
# physical parity).  Regression 2026-10-25: N5 g=0.5/0.9 and N7-9 g=0.9 reproduce the existing checkpoints to <= 8e-14,
# N10 g=0.9 E0 matches Fig.3 to 2e-14.  Independent output root results/st_supp_20261025/N*; existing points are skipped.
set -uo pipefail
B=/nfs/work/researcher/Tcc_v0.0.1_20261011; R=$B/review/st_supp_20261025; O=$B/results/st_supp_20261025
source $B/env.sh
export TCC_GIT_COMMIT="$(cat $B/code_v027/COMMIT)" OPENBLAS_NUM_THREADS=1
T=""; test -x /usr/bin/time && T="/usr/bin/time -v"
echo "ST_JOB_START $(date -Is) $(hostname) runner_sha=$(sha256sum $R/st_runner.jl | cut -c1-16)"
declare -A G
G[5]="0.3=0x1.3333333333333p-2,0.7=0x1.6666666666666p-1,1=0x1.0000000000000p+0,1.5=0x1.8000000000000p+0,3=0x1.8000000000000p+1,10=0x1.4000000000000p+3,0.4=0x1.999999999999ap-2,0.6=0x1.3333333333333p-1,0.8=0x1.999999999999ap-1,1.1=0x1.199999999999ap+0,1.2=0x1.3333333333333p+0,1.3=0x1.4cccccccccccdp+0,1.4=0x1.6666666666666p+0,1.6=0x1.999999999999ap+0,1.7=0x1.b333333333333p+0,1.8=0x1.ccccccccccccdp+0,1.9=0x1.e666666666666p+0,2=0x1.0000000000000p+1"
G[7]="0.3=0x1.3333333333333p-2,0.7=0x1.6666666666666p-1,1=0x1.0000000000000p+0,1.5=0x1.8000000000000p+0,3=0x1.8000000000000p+1,10=0x1.4000000000000p+3,0.4=0x1.999999999999ap-2,0.5=0x1.0000000000000p-1,0.6=0x1.3333333333333p-1,0.8=0x1.999999999999ap-1,1.1=0x1.199999999999ap+0,1.2=0x1.3333333333333p+0,1.3=0x1.4cccccccccccdp+0,1.4=0x1.6666666666666p+0,1.6=0x1.999999999999ap+0,1.7=0x1.b333333333333p+0,1.8=0x1.ccccccccccccdp+0,1.9=0x1.e666666666666p+0,2=0x1.0000000000000p+1"
G[8]="${G[7]}"
G[9]="${G[7]}"
G[10]="0.3=0x1.3333333333333p-2,0.7=0x1.6666666666666p-1,0.9=0x1.ccccccccccccdp-1,1=0x1.0000000000000p+0,1.5=0x1.8000000000000p+0,3=0x1.8000000000000p+1,10=0x1.4000000000000p+3,0.4=0x1.999999999999ap-2,0.5=0x1.0000000000000p-1,0.6=0x1.3333333333333p-1,0.8=0x1.999999999999ap-1,1.1=0x1.199999999999ap+0,1.2=0x1.3333333333333p+0,1.3=0x1.4cccccccccccdp+0,1.4=0x1.6666666666666p+0,1.6=0x1.999999999999ap+0,1.7=0x1.b333333333333p+0,1.8=0x1.ccccccccccccdp+0,1.9=0x1.e666666666666p+0,2=0x1.0000000000000p+1"
fail=0
for n in 5 7 8 9 10; do
    echo "ST_N_START N=$n $(date -Is)"
    $T $JULIA --startup-file=no --project=$TCC_PROJECT --threads=16 $R/st_runner.jl $n $O/N$n "${G[$n]}" 2>&1 | grep --line-buffered -vE "^\[ Info"
    rc=${PIPESTATUS[0]}
    echo "ST_N_END N=$n rc=$rc $(date -Is)"
    [ $rc = 0 ] || fail=1
done
[ $fail = 0 ] && echo ST_JOB_DONE $(date -Is) || { echo ST_JOB_FAIL $(date -Is); exit 1; }
