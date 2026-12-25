#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=64 --hint=nomultithread --mem=96G
#SBATCH --time=06:00:00
#SBATCH --job-name=fig3_m2_N11
#SBATCH --output=/nfs/work/researcher/Tcc_v0.0.1_20261011/review/fig3_m2_20261023/fig3_m2_N11-%j.out
# Fig.3b/c N11 points of fig3_vector_audit_20261023 (POINT_ACTIONS): ground+phi re-solved at the exact g (hex), g* first.
set -uo pipefail
B=/nfs/work/researcher/Tcc_v0.0.1_20261011; R=$B/review/fig3_m2_20261023; O=$B/results/fig3_m2_20261023
source $B/env.sh
export TCC_GIT_COMMIT="$(cat $B/code_v027/COMMIT)" OPENBLAS_NUM_THREADS=1
echo "FIG3_JOB_START $(date -Is) $(hostname) runner_sha=$(sha256sum $R/fig3_m2_runner_v2.jl | cut -c1-16)"
/usr/bin/time -v $JULIA --startup-file=no --project=$TCC_PROJECT --threads=64 $R/fig3_m2_runner_v2.jl 11 $O/N11 "0x1.ccccccccccccdp-1,0x1.e32ca57a786c2p-1,0x1.f360c689d7914p-1,0x1.f5c28f5c28f5cp-1" 0.9753477137817606 "" "" 2>&1 | grep -vE "^\[ Info"
rc=${PIPESTATUS[0]}
[ $rc = 0 ] && echo FIG3_JOB_DONE $(date -Is) || { echo FIG3_JOB_FAIL $(date -Is) rc=$rc; exit 1; }