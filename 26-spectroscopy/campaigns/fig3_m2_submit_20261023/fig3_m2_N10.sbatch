#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=16 --hint=nomultithread --mem=32G
#SBATCH --time=03:00:00
#SBATCH --job-name=fig3_m2_N10
#SBATCH --output=/nfs/work/researcher/Tcc_v0.0.1_20261011/review/fig3_m2_20261023/fig3_m2_N10-%j.out
# Fig.3b/c N10 points of fig3_vector_audit_20261023 (POINT_ACTIONS): ground+phi re-solved at the exact g (hex), g* first.
set -uo pipefail
B=/nfs/work/researcher/Tcc_v0.0.1_20261011; R=$B/review/fig3_m2_20261023; O=$B/results/fig3_m2_20261023
source $B/env.sh
export TCC_GIT_COMMIT="$(cat $B/code_v027/COMMIT)" OPENBLAS_NUM_THREADS=1
echo "FIG3_JOB_START $(date -Is) $(hostname) runner_sha=$(sha256sum $R/fig3_m2_runner_v2.jl | cut -c1-16)"
/usr/bin/time -v $JULIA --startup-file=no --project=$TCC_PROJECT --threads=16 $R/fig3_m2_runner_v2.jl 10 $O/N10 "0x1.e326394face68p-1,0x1.e32ca57a786c2p-1" 0.9437 "/nfs/work/researcher/Tcc_v0.0.1_20261011/results/hiscalar_3334/N10/tune/points" "" 2>&1 | grep -vE "^\[ Info"
rc=${PIPESTATUS[0]}
[ $rc = 0 ] && echo FIG3_JOB_DONE $(date -Is) || { echo FIG3_JOB_FAIL $(date -Is) rc=$rc; exit 1; }