#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=64 --hint=nomultithread --exclusive --mem=0
#SBATCH --constraint=epyc9755 --exclude=example-node-384-[0,2,4]
#SBATCH --no-requeue
#SBATCH --time=3-00:00:00
#SBATCH --job-name=n12prep_fullQ
#SBATCH --output=/nfs/work/researcher/Tcc_v0.0.1_20261011/review/n12_blind_prep_20261024/fullq_N12-%j.out
# fullQ only, reusing the parity of job 5441 (results/parity_20261024/N12).  5441 stopped at its coverage gate:
# parity_kk covers 11 of 12 (sA,sB,L); the missing one is (0,0) L3, which has no KK-projected modes because the
# L3->L4 edge is absent.  Gate here: exactly those 11, nothing else missing.
set -uo pipefail
B=/nfs/work/researcher/Tcc_v0.0.1_20261011
P=$B/review/n12_blind_prep_20261024; S=$B/results/N12_shadow_20261024
PO=$B/results/parity_20261024/N12; FO=$B/results/fullQ_20261024
test -e $FO && { echo "FAIL output exists: $FO"; exit 1; }
grep -q PARITY_DONE $P/parity_N12-5441.log || { echo "FAIL parity 5441 not done"; exit 1; }
HAVE=$(awk -F, 'NR>1{print $1","$2","$3}' $PO/parity_kk.csv | sort -u | tr '\n' ' ')
WANT="0,0,0 0,0,1 0,0,2 0,1,0 0,1,1 0,1,2 0,1,3 0,2,0 0,2,1 0,2,2 0,2,3 "
[ "$HAVE" = "$WANT" ] || { echo "FAIL parity_kk coverage: $HAVE"; exit 1; }
echo "PARITY_REUSED 5441 sectors=11 (0,0,3 absent by design) sha=$(sha256sum $PO/parity_kk.csv | cut -c1-16)"
source $B/env.sh
export OPENBLAS_NUM_THREADS=1
J="$JULIA --startup-file=no --project=$TCC_PROJECT --threads=64"
T=""; test -x /usr/bin/time && T="/usr/bin/time -v"
MEM=$P/fullq_N12-$SLURM_JOB_ID.mem.tsv
( echo -e "time\tjulia_rss_kib\tnode_avail_kib"
  while sleep 60; do echo -e "$(date +%m-%d_%H:%M)\t$(ps -C julia -o rss= | awk '{s+=$1} END{print s+0}')\t$(awk '/MemAvailable/{print $2}' /proc/meminfo)"; done ) > $MEM &
SAMPLER=$!
trap 'kill $SAMPLER 2>/dev/null' EXIT
echo "JOB_START $(date -Is) $(hostname)"; sha256sum $P/xy_full_sources_sectors.jl

export TCC_GIT_COMMIT="$(cat $B/code_v027/COMMIT)" TCC_XY_TCC_SOURCE=$B/code_v027/v027/Tcc_v0.0.1/src/Tcc.jl TCC_XY_WORKERS=64
export TCC_XY_SECTORS="0,1;0,2;0,0"
$J $P/xy_full_sources_sectors.jl --self-test || { echo FAIL_FULLQ_SELFTEST; exit 1; }
$T $J $P/xy_full_sources_sectors.jl $S/coverage_run.toml $FO $PO/parity_kk.csv 3 > $P/fullq_N12-$SLURM_JOB_ID.log 2>&1 || { echo FAIL_FULLQ; tail -n 8 $P/fullq_N12-$SLURM_JOB_ID.log; exit 1; }
grep -E 'FULLQ_(EDGE|DONE)|Elapsed|Maximum resident' $P/fullq_N12-$SLURM_JOB_ID.log
echo "peak_julia_rss_GiB $(awk 'NR>1 && $2>m{m=$2} END{printf "%.1f", m/1048576}' $MEM)"
echo "JOB_ALL_PASS $(date -Is)"
