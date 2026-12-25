#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=64 --hint=nomultithread --exclusive --mem=0
#SBATCH --constraint=epyc9755 --exclude=example-node-384-[0,2,4]
#SBATCH --no-requeue
#SBATCH --time=3-00:00:00
#SBATCH --job-name=n12prep_parity_fullQ
#SBATCH --output=/nfs/work/researcher/Tcc_v0.0.1_20261011/review/n12_blind_prep_20261024/parity_fullq_N12-%j.out
# N12 (L<=3) parity + fullQ on the shadow run (3888 + kkext; (0,0) L3 lacks the L3->4 KK edge).
# Submit only after regress_N5 printed REGRESS_ALL_PASS and build_shadow.sh printed SHADOW_DONE.
set -uo pipefail
B=/nfs/work/researcher/Tcc_v0.0.1_20261011
P=$B/review/n12_blind_prep_20261024; S=$B/results/N12_shadow_20261024
PO=$B/results/parity_20261024/N12; FO=$B/results/fullQ_20261024
for d in $PO $FO; do test -e $d && { echo "FAIL output exists: $d"; exit 1; }; done
grep -q SHADOW_DONE $P/build_shadow.log || { echo "FAIL shadow not built"; exit 1; }
source $B/env.sh
export OPENBLAS_NUM_THREADS=1
J="$JULIA --startup-file=no --project=$TCC_PROJECT --threads=64"
T=""; test -x /usr/bin/time && T="/usr/bin/time -v"
MEM=$P/parity_fullq_N12-$SLURM_JOB_ID.mem.tsv
( echo -e "time\tjulia_rss_kib\tnode_avail_kib"
  while sleep 60; do echo -e "$(date +%m-%d_%H:%M)\t$(ps -C julia -o rss= | awk '{s+=$1} END{print s+0}')\t$(awk '/MemAvailable/{print $2}' /proc/meminfo)"; done ) > $MEM &
SAMPLER=$!
trap 'kill $SAMPLER 2>/dev/null' EXIT
echo "JOB_START $(date -Is) $(hostname)"; sha256sum $P/parity_run_targetonly.jl $P/xy_full_sources_sectors.jl

# (1) parity of blocks + targets; the four N12b-type sectors use their target windows
export TCC_GIT_COMMIT="$(cat $B/code_v024/COMMIT)" PARITY_TARGET_ONLY="0,0,1;0,0,3;0,1,0;0,1,2"
$T $J $P/parity_run_targetonly.jl $S/coverage_run.toml $PO targets > $P/parity_N12-$SLURM_JOB_ID.log 2>&1 || { echo FAIL_PARITY; exit 1; }
grep -E 'PARITY_(BLOCK|KK|DONE|KK_SKIP)' $P/parity_N12-$SLURM_JOB_ID.log
grep -q PARITY_KK_SKIP $P/parity_N12-$SLURM_JOB_ID.log && { echo "FAIL_PARITY projection skipped"; exit 1; }
NS=$(awk -F, 'NR>1{print $1","$2","$3}' $PO/parity_kk.csv | sort -u | wc -l)
[ "$NS" -eq 12 ] || { echo "FAIL_PARITY parity_kk covers $NS of 12 (sA,sB,L)"; exit 1; }
echo "PARITY_OK $(date -Is)"

# (2) fullQ integer-sector edges, pairs (0,1),(0,2),(0,0), ranks 0..3
export TCC_GIT_COMMIT="$(cat $B/code_v027/COMMIT)" TCC_XY_TCC_SOURCE=$B/code_v027/v027/Tcc_v0.0.1/src/Tcc.jl TCC_XY_WORKERS=64
export TCC_XY_SECTORS="0,1;0,2;0,0"
$J $P/xy_full_sources_sectors.jl --self-test || { echo FAIL_FULLQ_SELFTEST; exit 1; }
$T $J $P/xy_full_sources_sectors.jl $S/coverage_run.toml $FO $PO/parity_kk.csv 3 > $P/fullq_N12-$SLURM_JOB_ID.log 2>&1 || { echo FAIL_FULLQ; tail -n 5 $P/fullq_N12-$SLURM_JOB_ID.log; exit 1; }
grep -E 'FULLQ_(EDGE|DONE)|Elapsed|Maximum resident' $P/fullq_N12-$SLURM_JOB_ID.log
echo "peak_julia_rss_GiB $(awk 'NR>1 && $2>m{m=$2} END{printf "%.1f", m/1048576}' $MEM)"
echo "JOB_ALL_PASS $(date -Is)"
