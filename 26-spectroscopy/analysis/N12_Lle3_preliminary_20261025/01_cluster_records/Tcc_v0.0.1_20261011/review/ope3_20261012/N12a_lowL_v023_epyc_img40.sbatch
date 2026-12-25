#!/bin/bash
#SBATCH --partition=long
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=96 --hint=nomultithread --exclusive --mem=0
#SBATCH --constraint=epyc9755
#SBATCH --no-requeue
#SBATCH --time=6-00:00:00
#SBATCH --job-name=Tcc_ope3_N12a_e9
#SBATCH --output=/nfs/work/researcher/Tcc_v0.0.1_20261011/logs/ope3_20261012-%j-N12a_lowL_epyc.out
# Memory pilot of 5227 (held): same code_v023 and output dir, image_bytes 40e9; finished edges are reused from their checkpoints.
source /nfs/work/researcher/Tcc_v0.0.1_20261011/env.sh
export TCC_GIT_COMMIT="$(cat /nfs/work/researcher/Tcc_v0.0.1_20261011/code_v023/COMMIT)"
T=""; test -x /usr/bin/time && T="/usr/bin/time -v"
LOG=/nfs/work/researcher/Tcc_v0.0.1_20261011/logs/ope3_20261012-$SLURM_JOB_ID-N12.log
MEM=/nfs/work/researcher/Tcc_v0.0.1_20261011/logs/ope3_20261012-$SLURM_JOB_ID-N12.mem.tsv
echo "OPE3_JOB_START $(date -Is) node=$(hostname) mem_total_kib=$(awk '/MemTotal/{print $2}' /proc/meminfo)"
( echo -e "time\tjulia_rss_kib\tnode_avail_kib"
  while sleep 60; do
    echo -e "$(date +%m-%d_%H:%M)\t$(ps -C julia -o rss= | awk '{s+=$1} END{print s+0}')\t$(awk '/MemAvailable/{print $2}' /proc/meminfo)"
  done ) > $MEM &
SAMPLER=$!
JL="$JULIA --startup-file=no --project=$TCC_PROJECT --threads=96 /nfs/work/researcher/Tcc_v0.0.1_20261011/code_v023/v023/Tcc_v0.0.1/bench/ope3_run.jl"
echo "== N12 $(date -Is)"; $T $JL /nfs/work/researcher/Tcc_v0.0.1_20261011/results/supp_v0116_20261012/N12/coverage_run.toml /nfs/work/researcher/Tcc_v0.0.1_20261011/results/ope3_20261012/N12 /nfs/work/researcher/Tcc_v0.0.1_20261011/review/ope3_20261012/prod_epyc9755_hl2_img40.toml > $LOG 2>&1
RC=$?
kill $SAMPLER 2>/dev/null
grep -E "OPE3_(EDGE|FINISHED)" $LOG
[ $RC -eq 0 ] && grep -q OPE3_FINISHED $LOG && echo OPE3_DONE || echo "FAIL_N12 rc=$RC"
echo "peak_julia_rss_kib $(awk 'NR>1 && $2>m{m=$2} END{print m+0}' $MEM)"
echo OPE3_JOB_END $(date -Is)
