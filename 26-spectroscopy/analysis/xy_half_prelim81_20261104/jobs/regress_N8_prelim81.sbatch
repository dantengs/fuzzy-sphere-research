#!/bin/bash
# Gate of stageB-v2.1-prelim81 (2026-11-04) on N8 half, XY_MAX_KK_L=1 (the N12 low-L layout).
#   A. reference with v2.1: windows L0,L1; L2 stopped at the k=81 partial (copied aside), resumed to
#      completion; KK/OPE.  verify_stageB must pass.
#   C. control: prelim81 on A's complete windows (symlinks), no partial -> lean_compare.jl vs A must pass
#      (the variant without a partial window is the v2.1 run).
#   P. prelim81 on A's L0/L1 and the k=81 partial of L2, with the partial complement check
#      -> prelim_regress_check.py vs A must pass (phi->J identical, L1 C2=3 Delta<4.7 modes within 1e-3).
# Same node type and thread count as 5815/6193 (epyc9755, 64 threads).
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --hint=nomultithread
#SBATCH --nodelist=example-node-384-1
#SBATCH --mem=200G
#SBATCH --no-requeue
#SBATCH --time=4:00:00
#SBATCH --job-name=XYprelim81_regress_N8
#SBATCH --output=/nfs/work/researcher/Tcc_XY_Prelim81_20261104/logs/regress_N8_prelim81-%j.out
set -euo pipefail
B=/nfs/work/researcher/Tcc_v0.0.1_20261011
X=/nfs/work/researcher/Tcc_XY_Missing_20261017
R21=/nfs/work/researcher/Tcc_XY_Lean_v21_20261102
R=/nfs/work/researcher/Tcc_XY_Prelim81_20261104
source "$B/env.sh"
test "$(cat "$B/code_v027/COMMIT")" = 232da369f399e6ec09574dc5f1a67df1e6352a6a
(cd "$R21" && sha256sum -c lean.sha256)
(cd "$R" && sha256sum -c prelim81.sha256)
export TCC_GIT_COMMIT=232da369f399e6ec09574dc5f1a67df1e6352a6a
export TCC_SOURCE_FILE="$B/code_v027/v027/Tcc_v0.0.1/src/Tcc.jl"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export XY_MEMORY_LIMIT_BYTES=$((SLURM_MEM_PER_NODE * 1024 * 1024 * 85 / 100))
export XY_KK_SOURCE_DMAX=6.8 XY_MAX_KK_L=1
J=("$JULIA" --startup-file=no --project="$TCC_PROJECT" --threads=64)
IN="$X/inputs/N8/coverage_run.toml"; O3="$B/results/ope3_20261016/N8"
V21="$R21/code/xy_half_lean.jl"; PRE="$R/code/xy_half_prelim81.jl"
OUT="$R/regress/N8"; A="$OUT/ref"; C="$OUT/control"; P="$OUT/prelim81"; P81="$OUT/L2_k081.ckpt"
test ! -e "$OUT" || { echo "refusing to reuse $OUT"; exit 2; }
mkdir -p "$A"
fail(){ echo "PRELIM81_REGRESS_FAIL $*"; exit 4; }
"${J[@]}" "$PRE" --parse-only
"${J[@]}" "$PRE" --self-test
"${J[@]}" "$PRE" --api-check

echo "$(date +%m-%d_%H:%M:%S) == A1. v2.1 windows L0,L1"
XY_STAGE=windows XY_WINDOW_LS=0,1 "${J[@]}" "$V21" "$IN" "$A" "$O3" half 384 | tee "$OUT/A1.log"
grep -q "LEAN_WINDOWS_DONE N=8 sector=half L=\[0, 1\]" "$OUT/A1.log" || fail "A1"
echo "$(date +%m-%d_%H:%M:%S) == A2. v2.1 window L2, stop at the k=81 partial"
XY_STAGE=windows XY_WINDOW_LS=2 XY_STOP_AFTER_K=81 "${J[@]}" "$V21" "$IN" "$A" "$O3" half 384 | tee "$OUT/A2.log"
grep -q "LEAN_PARTIAL_STOP N=8 sector=half L=2 states=81 next_k=122" "$OUT/A2.log" || fail "A2: no stop at L2 k=81"
cp -a "$A/windows/partial/L2_k081.ckpt" "$P81"
test "$(sha256sum < "$P81/payload.jls" | awk '{print $1}')" = "$(tr -d '[:space:]' < "$P81/sha256.txt")" || fail "partial copy"
echo "$(date +%m-%d_%H:%M:%S) == A3. v2.1 resume L2 to completion"
XY_STAGE=windows XY_WINDOW_LS=2 "${J[@]}" "$V21" "$IN" "$A" "$O3" half 384 | tee "$OUT/A3.log"
grep -q "STAGEB_PARTIAL_RESUME L=2 states=81 k=81 next_k=122" "$OUT/A3.log" || fail "A3: no resume from k=81"
test -d "$A/windows/L2.ckpt" || fail "A3: L2 window missing"
echo "$(date +%m-%d_%H:%M:%S) == A4. v2.1 KK/OPE"
XY_STAGE=all XY_WINDOW_LS= "${J[@]}" "$V21" "$IN" "$A" "$O3" half 384 | tee "$OUT/A4.log"
python3 "$X/code/verify_stageB.py" "$A"

echo "$(date +%m-%d_%H:%M:%S) == C. prelim81 on complete windows (control)"
mkdir -p "$C/windows"; ln -s "$A/segment.ckpt" "$C/segment.ckpt"
for L in 0 1 2; do ln -s "$A/windows/L$L.ckpt" "$C/windows/L$L.ckpt"; done
XY_STAGE=all XY_WINDOW_LS= "${J[@]}" "$PRE" "$IN" "$C" "$O3" half 384 | tee "$OUT/C.log"
python3 "$X/code/verify_stageB.py" "$C"
"${J[@]}" "$R21/code/lean_compare.jl" "$A" "$C" 1 "$OUT/compare_ref_control.toml" | tee "$OUT/compare_ref_control.log"
grep -q "^LEAN_COMPARE_PASS" "$OUT/compare_ref_control.log" || fail "C: control differs from v2.1"
test "$(tail -n +2 "$C/prelim_truncated_sources.csv" | grep -c .)" = 0 || fail "C: sources truncated with complete windows"

echo "$(date +%m-%d_%H:%M:%S) == P. prelim81 on L0,L1 + the k=81 partial of L2"
mkdir -p "$P/windows"; ln -s "$A/segment.ckpt" "$P/segment.ckpt"
for L in 0 1; do ln -s "$A/windows/L$L.ckpt" "$P/windows/L$L.ckpt"; done
XY_STAGE=all XY_WINDOW_LS= XY_PRELIM_L2_PARTIAL="$P81" XY_PRELIM_COMPLEMENT=1 \
  "${J[@]}" "$PRE" "$IN" "$P" "$O3" half 384 | tee "$OUT/P.log"
grep -q "PRELIM_COMPLEMENT_PASS" "$OUT/P.log" || fail "P: partial complement check"
python3 "$X/code/verify_stageB.py" "$P"
python3 "$R/code/prelim_regress_check.py" "$A" "$P" | tee "$OUT/check_ref_prelim81.log"
grep -q "^PRELIM81_REGRESS_N8_PASS" "$OUT/check_ref_prelim81.log" || fail "P: check"

(cd "$R21" && sha256sum -c lean.sha256)
(cd "$R" && sha256sum -c prelim81.sha256)
echo PRELIM81_REGRESS_N8_ALL_PASS
