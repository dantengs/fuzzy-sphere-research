#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=32 --hint=nomultithread --mem=150G
#SBATCH --exclude=xeon8488c-1536-0,epyc7j13-256-[0-2]
#SBATCH --time=06:00:00
#SBATCH --job-name=kkext2_N12_classify
#SBATCH --output=/nfs/work/researcher/Tcc_v0.0.1_20261011/review/kkhelper_20261021/N12/kkext2_N12_classify-%j.out
# KK classification of the N12b-type spaces from the run's target windows (kk_ext_helper_v2.jl, code_v027).
# Writes only under results/supp_v0116_20261012/N12_kkext (run directory is read only).
set -uo pipefail
B=/nfs/work/researcher/Tcc_v0.0.1_20261011; W=$B/review/kkhelper_20261021
source $B/env.sh
export TCC_GIT_COMMIT="$(cat $B/code_v027/COMMIT)" OPENBLAS_NUM_THREADS=1
CFG=$B/results/supp_v0116_20261012/N12a_v027.toml
EXT=$B/results/supp_v0116_20261012/N12_kkext
SRC="0,0,1;0,0,3;0,1,0;0,1,2"
T=""; test -x /usr/bin/time && T="/usr/bin/time -v"
J="$T $JULIA --startup-file=no --project=$TCC_PROJECT --threads=32"
echo "KKEXT_JOB_START $(date -Is) $(hostname) helper_sha=$(sha256sum $W/kk_ext_helper_v2.jl | cut -c1-16)"
$J $W/kk_ext_helper_v2.jl $CFG $EXT "$SRC" classify && echo KKEXT_JOB_DONE $(date -Is) || { echo KKEXT_JOB_FAIL $(date -Is); exit 1; }
