#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=16 --hint=nomultithread --mem=32G
#SBATCH --time=02:00:00
#SBATCH --job-name=fig3w_N10
#SBATCH --output=/nfs/work/researcher/Tcc_v0.0.1_20261011/review/fig3_m2_20261023/fig3w_N10_r2-%j.out
# Fig.3 wide grid (fig3_extension_plan_20261024: P1+P2+P3 for N10, deduplicated against the 40 measured points),
# runner v3 (degenerate-cluster C2/P resolution for g=0), g* control first, independent output root fig3_m2_wide_20261024.
set -uo pipefail
B=/nfs/work/researcher/Tcc_v0.0.1_20261011; R=$B/review/fig3_m2_20261023; O=$B/results/fig3_m2_wide_20261024
source $B/env.sh
export TCC_GIT_COMMIT="$(cat $B/code_v027/COMMIT)" OPENBLAS_NUM_THREADS=1
T=""; test -x /usr/bin/time && T="/usr/bin/time -v"
echo "FIG3_JOB_START $(date -Is) $(hostname) runner_sha=$(sha256sum $R/fig3_m2_runner_v3.jl | cut -c1-16)"
$T $JULIA --startup-file=no --project=$TCC_PROJECT --threads=16 $R/fig3_m2_runner_v3.jl 10 $O/N10 "0x0.0p+0,0x1.999999999999ap-4,0x1.999999999999ap-3,0x1.3333333333333p-2,0x1.999999999999ap-2,0x1.0000000000000p-1,0x1.3333333333333p-1,0x1.6666666666666p-1,0x1.999999999999ap-1,0x1.c51eb851eb852p-1,0x1.ca3d70a3d70a4p-1,0x1.ccccccccccccdp-1,0x1.cf5c28f5c28f6p-1,0x1.0000000000000p+0,0x1.199999999999ap+0,0x1.3333333333333p+0,0x1.4cccccccccccdp+0,0x1.6666666666666p+0,0x1.8000000000000p+0,0x1.999999999999ap+0,0x1.b333333333333p+0,0x1.ccccccccccccdp+0,0x1.e666666666666p+0,0x1.0000000000000p+1" 0.9437 "/nfs/work/researcher/Tcc_v0.0.1_20261011/results/hiscalar_3334/N10/tune/points" "" 2>&1 | grep -vE "^\[ Info"
rc=${PIPESTATUS[0]}
[ $rc = 0 ] && echo FIG3_JOB_DONE $(date -Is) || { echo FIG3_JOB_FAIL $(date -Is) rc=$rc; exit 1; }