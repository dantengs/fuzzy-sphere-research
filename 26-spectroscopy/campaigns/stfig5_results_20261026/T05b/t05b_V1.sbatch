#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=16 --hint=nomultithread --mem=64G
#SBATCH --time=04:00:00
#SBATCH --job-name=t05b_V1
#SBATCH --output=/nfs/work/researcher/Tcc_v0.0.1_20261011/review/t05b_20261026/logs/%x-%j.out
# T05b V1 (read-only, no eigensolves): overlap chains for N11 and N12.
#   N11: stfig5 grid chain (its own basis; the reused g=0.9 is bridged 0.8 -> 1.0) and the V3 local chain
#        0.8 - 0.9 - g* - 1.0 (V3 basis; linked to stfig5 through identical energies in t05b_analyze.py);
#   N12: one pooled chain over stfig5 N12_B / N12_L and the V4 g* roots (all the same segment checkpoint).
# Submit after V3 / V4-B / V4-L:  sbatch --nodelist=xeon8474c-512-1 --dependency=afterany:<V3>:<V4B>:<V4L> t05b_V1.sbatch
set -uo pipefail
B=/nfs/work/researcher/Tcc_v0.0.1_20261011; R=$B/review/t05b_20261026; O=$B/results/stfig5_T05b_20261026; S5=$B/results/stfig5_20261025
source $B/env.sh
export OPENBLAS_NUM_THREADS=16
J="$JULIA --startup-file=no --threads=16 $R/overlap_chain.jl"
echo "T05B_JOB_START $(date -Is) $(hostname) job=$SLURM_JOB_ID ovl_sha=$(sha256sum $R/overlap_chain.jl | cut -c1-16)"
fail=0
$J 11 $O/overlaps/ovl_N11_stfig5.csv $S5/N11 2>&1 | grep -E "OVL_(START|DONE)|ERROR";               [ ${PIPESTATUS[0]} = 0 ] || fail=1
$J 11 $O/overlaps/ovl_N11_V3.csv $O/N11loc 2>&1 | grep -E "OVL_(START|DONE)|ERROR";                 [ ${PIPESTATUS[0]} = 0 ] || fail=1
$J 12 $O/overlaps/ovl_N12.csv $O/N12g_B $O/N12g_L $S5/N12_B $S5/N12_L 2>&1 | grep -E "OVL_(START|DONE)|ERROR"; [ ${PIPESTATUS[0]} = 0 ] || fail=1
[ $fail = 0 ] && echo T05B_JOB_DONE $(date -Is) || { echo T05B_JOB_FAIL $(date -Is); exit 1; }
