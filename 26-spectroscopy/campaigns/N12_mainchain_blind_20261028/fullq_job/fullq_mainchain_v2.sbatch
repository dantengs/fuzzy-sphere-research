#!/bin/bash
# v2 (2026-10-28, Claude): fullq_mainchain.sbatch with
#   * node xeon8474c-512-1 instead of --constraint=epyc9755 (all epyc9755 nodes are held by other projects' jobs);
#   * gate: parity_kk.csv of 3675 must cover all 12 (sA,sB,L) of the main chain, including (0,0) L3;
#   * per-minute memory sampler as in the 5537 shadow fullQ.
# Inputs, script, SHAs, environment and output directory are unchanged from v1.
#SBATCH --partition=normal
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=64 --hint=nomultithread
#SBATCH --exclusive --mem=350G
#SBATCH --nodelist=xeon8474c-512-1
#SBATCH --time=12:00:00
#SBATCH --no-requeue
#SBATCH --job-name=N12_main_fullQ
#SBATCH --output=/nfs/work/researcher/Tcc_v0.0.1_20261011/review/n12_mainchain_blind_20261028/fullq-%j.out
set -euo pipefail
B=/nfs/work/researcher/Tcc_v0.0.1_20261011
P=$B/review/n12_mainchain_blind_20261028
R=$B/results/supp_v0116_20261012/N12
PARITY=$B/results/parity_20261013/N12/parity_kk.csv
OUT=$B/results/fullQ_mainchain_20261028
exec 9>"$P/fullq.writer.lock"
flock -n 9 || { echo FAIL_OTHER_WRITER; exit 1; }
test ! -e "$OUT/N12" || { echo FAIL_NEW_OUTPUT_REQUIRED; exit 1; }
test "$(sha256sum "$PARITY" | cut -d' ' -f1)" = "420729297e3d0720b54df8cb09069ddcc00843d8e89bc71bcde7ce4980182478"
test "$(sha256sum "$R/coverage_run.toml" | cut -d' ' -f1)" = "ae8089edcd561099c882e6cf0ca4f80edea38fc9283fdbc29f076b62783e9f0b"
test "$(sha256sum "$P/xy_full_sources_sectors.jl" | cut -d' ' -f1)" = "e561eb36763e758e34430b412f8ef267154ad05e429ce45197a2d0bde2d44fba"
HAVE=$(awk -F, 'NR>1{print $1","$2","$3}' "$PARITY" | sort -u | tr '\n' ' ')
WANT="0,0,0 0,0,1 0,0,2 0,0,3 0,1,0 0,1,1 0,1,2 0,1,3 0,2,0 0,2,1 0,2,2 0,2,3 "
[ "$HAVE" = "$WANT" ] || { echo "FAIL parity_kk coverage: $HAVE"; exit 1; }
echo "PARITY_REUSED 3675 sectors=12"
source "$B/env.sh"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 JULIA_PKG_PRECOMPILE_AUTO=0
export TCC_GIT_COMMIT="$(cat "$B/code_v027/COMMIT")"
test "$TCC_GIT_COMMIT" = "232da369f399e6ec09574dc5f1a67df1e6352a6a"
export TCC_XY_TCC_SOURCE="$B/code_v027/v027/Tcc_v0.0.1/src/Tcc.jl"
export TCC_EXPECTED_TREE_SHA='5da4202f25c0137fc4a98d9849ed3560fc7f104823c5c5f037b59a4a0d675dd6'
export TCC_XY_WORKERS=64 TCC_XY_IMAGE_BYTES=4e9 TCC_XY_SECTORS='0,1;0,2;0,0'
MEM=$P/fullq-$SLURM_JOB_ID.mem.tsv
( echo -e "time\tjulia_rss_kib\tnode_avail_kib"
  while sleep 60; do echo -e "$(date +%m-%d_%H:%M)\t$(ps -C julia -o rss= | awk '{s+=$1} END{print s+0}')\t$(awk '/MemAvailable/{print $2}' /proc/meminfo)"; done ) > "$MEM" &
SAMPLER=$!
trap 'kill $SAMPLER 2>/dev/null || true' EXIT
echo "MAINCHAIN_FULLQ_START $(date -Is) $(hostname) source=3889 parity=3675"
"$JULIA" --startup-file=no --project="$TCC_PROJECT" --threads=1 "$P/check_source_tree.jl"
"$JULIA" --startup-file=no --project="$TCC_PROJECT" --threads=64 "$P/xy_full_sources_sectors.jl" --self-test
T=""; test -x /usr/bin/time && T="/usr/bin/time -v"     # xeon8474c-512-1 has no /usr/bin/time (job 5812)
$T "$JULIA" --startup-file=no --project="$TCC_PROJECT" --threads=64 \
 "$P/xy_full_sources_sectors.jl" "$R/coverage_run.toml" "$OUT" "$PARITY" 3 \
 > "$P/fullq-$SLURM_JOB_ID.log" 2>&1 || { echo FAIL_FULLQ; tail -n 8 "$P/fullq-$SLURM_JOB_ID.log"; exit 1; }
grep -E 'FULLQ_(EDGE|DONE)|Elapsed|Maximum resident' "$P/fullq-$SLURM_JOB_ID.log" || true
grep -q 'FULLQ_DONE' "$P/fullq-$SLURM_JOB_ID.log" || { echo FAIL_NO_FULLQ_DONE; exit 1; }
echo "peak_julia_rss_GiB $(awk 'NR>1 && $2>m{m=$2} END{printf "%.1f", m/1048576}' "$MEM")"
echo "JOB_ALL_PASS $(date -Is)"
