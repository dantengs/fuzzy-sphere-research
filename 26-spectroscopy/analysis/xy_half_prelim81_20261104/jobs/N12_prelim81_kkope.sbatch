#!/bin/bash
# N12 half sector, PRELIMINARY low-L KK/OPE (stageB-v2.1-prelim81, 2026-11-04):
#   L0, L1 = complete v2.0 windows of 5821 (Tcc_XY_Lean_20261028/stageB/half/N12, symlinked, read-only);
#   L2     = the k=81 partial window of 6194 (Tcc_XY_Lean_v21_20261102/stageB/half/N12_L2, read-only),
#            frontier 24.196 (Delta 6.33) < need 24.94 (Delta 6.80);
#   KK sources L0-L1 below every target frontier, OPE L0-L1, then the complement check of the partial.
# Not the same method as N<=11 (L1 sources above Delta~6.3 are removed); the formal result is the
# v2.0 KK/OPE after 5824.  Needs the N8 gate PRELIM81_REGRESS_N8_ALL_PASS.
#   sbatch --dependency=afterok:<regress> N12_prelim81_kkope.sbatch
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=128
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --nodelist=example-node-384-1
#SBATCH --mem=360G
#SBATCH --no-requeue
#SBATCH --time=4-00:00:00
#SBATCH --job-name=XYprelim81_N12_kkope
#SBATCH --output=/nfs/work/researcher/Tcc_XY_Prelim81_20261104/logs/N12_prelim81_kkope-%j.out
set -euo pipefail
B=/nfs/work/researcher/Tcc_v0.0.1_20261011
X=/nfs/work/researcher/Tcc_XY_Missing_20261017
R0=/nfs/work/researcher/Tcc_XY_Lean_20261028
R21=/nfs/work/researcher/Tcc_XY_Lean_v21_20261102
R=/nfs/work/researcher/Tcc_XY_Prelim81_20261104
source "$B/env.sh"
test "$(cat "$B/code_v027/COMMIT")" = 232da369f399e6ec09574dc5f1a67df1e6352a6a
(cd "$R" && sha256sum -c prelim81.sha256)
grep -q "^PRELIM81_REGRESS_N8_ALL_PASS" "$R"/logs/regress_N8_prelim81-*.out || { echo "N8 gate has not passed"; exit 3; }
export TCC_GIT_COMMIT=232da369f399e6ec09574dc5f1a67df1e6352a6a
export TCC_SOURCE_FILE="$B/code_v027/v027/Tcc_v0.0.1/src/Tcc.jl"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export XY_MEMORY_LIMIT_BYTES=$((SLURM_MEM_PER_NODE * 1024 * 1024 * 85 / 100))
export XY_KK_SOURCE_DMAX=6.8 XY_MAX_KK_L=1 XY_STAGE=all XY_WINDOW_LS=
HINT=$((SLURM_MEM_PER_NODE * 90 / 100))M
IN="$B/results/supp_v0116_20261012/N12/coverage_run.toml"
O3="$B/results/ope3_20261012/N12"
W0="$R0/stageB/half/N12"
PART="$R21/stageB/half/N12_L2/windows/partial/L2_k081.ckpt"
OUT="$R/stageB/half/N12_prelim81"
for L in 0 1; do test -d "$W0/windows/L$L.ckpt" || { echo "missing v2.0 window L$L"; exit 3; }; done
test -d "$PART" || { echo "missing partial $PART"; exit 3; }
cmp -s "$W0/segment.ckpt/sha256.txt" "$R21/stageB/half/N12_L2/segment.ckpt/sha256.txt" || { echo "segment of 6194 differs from v2.0"; exit 5; }
test ! -e "$OUT" || { echo "refusing to reuse $OUT"; exit 2; }
mkdir -p "$OUT/windows" "$R/logs"
ln -s "$W0/segment.ckpt" "$OUT/segment.ckpt"
for L in 0 1; do ln -s "$W0/windows/L$L.ckpt" "$OUT/windows/L$L.ckpt"; done
echo "partial $(cat "$PART/sha256.txt")  L0 $(cat "$W0/windows/L0.ckpt/sha256.txt")  L1 $(cat "$W0/windows/L1.ckpt/sha256.txt")"
MEM="$R/logs/N12_prelim81_kkope-$SLURM_JOB_ID.mem.tsv"
( echo -e "time\tjulia_rss_kib\tnode_avail_kib"
  while sleep 60; do echo -e "$(date +%m-%d_%H:%M)\t$(ps -C julia -o rss= | awk '{s+=$1} END{print s+0}')\t$(awk '/MemAvailable/{print $2}' /proc/meminfo)"; done ) > "$MEM" &
SAMPLER=$!
trap 'kill $SAMPLER 2>/dev/null || true' EXIT
LOG="$R/logs/N12_prelim81_kkope-$SLURM_JOB_ID.julia.out"
rc=0
XY_PRELIM_L2_PARTIAL="$PART" XY_PRELIM_COMPLEMENT=1 \
  "$JULIA" --startup-file=no --project="$TCC_PROJECT" --threads=128 --heap-size-hint="$HINT" \
  "$R/code/xy_half_prelim81.jl" "$IN" "$OUT" "$O3" half 384 > "$LOG" 2>&1 || rc=$?
kill $SAMPLER 2>/dev/null || true
grep -E "PRELIM_|STAGEB_KK_EDGE|STAGEB_OPE|STAGEB_RAW_CURRENT|STAGEB_DONE|LEAN_MEM" "$LOG" || true
echo "julia_exit $rc  peak_julia_rss_GiB $(awk 'NR>1 && $2>m{m=$2} END{printf "%.1f", m/1048576}' "$MEM")"
if [ -f "$OUT/stageB_manifest.toml" ]; then
  python3 "$X/code/verify_stageB.py" "$OUT" || rc=8
  python3 "$R/code/prelim_regress_check.py" "$OUT" J_ONLY
fi
(cd "$R" && sha256sum -c prelim81.sha256)
if [ "$rc" = 0 ]; then echo PRELIM81_N12_KKOPE_PASS; else echo "PRELIM81_N12_KKOPE_END rc=$rc"; exit "$rc"; fi
