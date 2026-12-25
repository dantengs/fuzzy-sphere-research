#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=128 --hint=nomultithread --mem=200G
#SBATCH --time=24:00:00
#SBATCH --job-name=fig3w_N12
#SBATCH --output=/nfs/work/researcher/Tcc_v0.0.1_20261011/review/fig3_m2_20261023/fig3w_N12-%j.out
# Fig.3 wide grid (fig3_extension_plan_20261024: P1+P2+P3 for N12, deduplicated against the 40 measured points),
# runner v3 (degenerate-cluster C2/P resolution for g=0), g* control first, independent output root fig3_m2_wide_20261024.
set -uo pipefail
B=/nfs/work/researcher/Tcc_v0.0.1_20261011; R=$B/review/fig3_m2_20261023; O=$B/results/fig3_m2_wide_20261024
source $B/env.sh
export TCC_GIT_COMMIT="$(cat $B/code_v027/COMMIT)" OPENBLAS_NUM_THREADS=1
echo "FIG3_JOB_START $(date -Is) $(hostname) runner_sha=$(sha256sum $R/fig3_m2_runner_v3.jl | cut -c1-16)"
/usr/bin/time -v $JULIA --startup-file=no --project=$TCC_PROJECT --threads=128 $R/fig3_m2_runner_v3.jl 12 $O/N12 "0x0.0p+0,0x1.999999999999ap-4,0x1.999999999999ap-3,0x1.3333333333333p-2,0x1.999999999999ap-2,0x1.0000000000000p-1,0x1.3333333333333p-1,0x1.6666666666666p-1,0x1.999999999999ap-1,0x1.c51eb851eb852p-1,0x1.ca3d70a3d70a4p-1,0x1.ccccccccccccdp-1,0x1.cf5c28f5c28f6p-1,0x1.0000000000000p+0,0x1.199999999999ap+0,0x1.3333333333333p+0,0x1.4cccccccccccdp+0,0x1.6666666666666p+0,0x1.8000000000000p+0,0x1.999999999999ap+0,0x1.b333333333333p+0,0x1.ccccccccccccdp+0,0x1.e666666666666p+0,0x1.0000000000000p+1" 1.0092383457693275 "" "/nfs/work/researcher/Zhou_v005_ParallelTune_20261006/inputs/N12/segment_spaces.ckpt" 2>&1 | grep -vE "^\[ Info"
rc=${PIPESTATUS[0]}
[ $rc = 0 ] && echo FIG3_JOB_DONE $(date -Is) || { echo FIG3_JOB_FAIL $(date -Is) rc=$rc; exit 1; }