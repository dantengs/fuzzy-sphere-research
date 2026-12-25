#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=128 --hint=nomultithread --mem=200G
#SBATCH --time=16:00:00
#SBATCH --job-name=fig3_m2_N12
#SBATCH --output=/nfs/work/researcher/Tcc_v0.0.1_20261011/review/fig3_m2_20261023/fig3_m2_N12-%j.out
# Fig.3b/c N12 points of fig3_vector_audit_20261023 (POINT_ACTIONS): ground+phi re-solved at the exact g (hex), g* first.
set -uo pipefail
B=/nfs/work/researcher/Tcc_v0.0.1_20261011; R=$B/review/fig3_m2_20261023; O=$B/results/fig3_m2_20261023
source $B/env.sh
export TCC_GIT_COMMIT="$(cat $B/code_v027/COMMIT)" OPENBLAS_NUM_THREADS=1
echo "FIG3_JOB_START $(date -Is) $(hostname) runner_sha=$(sha256sum $R/fig3_m2_runner_v2.jl | cut -c1-16)"
/usr/bin/time -v $JULIA --startup-file=no --project=$TCC_PROJECT --threads=128 $R/fig3_m2_runner_v2.jl 12 $O/N12 "0x1.e175416b1f3f5p-1,0x1.ebb2b20ef6499p-1,0x1.f0d16a60e1cebp-1,0x1.f360c689d7914p-1,0x1.f5f022b2cd53dp-1,0x1.fb0edb04b8d8fp-1,0x1.025a3ba38d07ap+0,0x1.025d71b8f2ca7p+0,0x1.02a625d447f19p+0" 1.0092383457693275 "" "/nfs/work/researcher/Zhou_v005_ParallelTune_20261006/inputs/N12/segment_spaces.ckpt" 2>&1 | grep -vE "^\[ Info"
rc=${PIPESTATUS[0]}
[ $rc = 0 ] && echo FIG3_JOB_DONE $(date -Is) || { echo FIG3_JOB_FAIL $(date -Is) rc=$rc; exit 1; }