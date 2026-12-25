#!/bin/bash
# R2 gate of stageB-v2.1-lean (2026-11-02): checkpoint / resume / v2.0 compatibility on N8 half.
# Starts from the v2.0.0 R1 output (job 5815, regress/N8/lean): its binding, segment and L0/L1
# windows are copied into a fresh directory, then v2.1
#   A. solves L2-L4 with XY_STOP_AFTER_K=54: must stop in L2 after saving partial k=54;
#   B. reruns without the stop: must resume L2 from that partial (next k 81) and finish L2-L4;
#   C. runs KK/OPE on the mixed v2.0 (L0, L1) + v2.1 (L2-L4) windows;
# and the result must pass verify_stageB and the R1 tolerance gate against the v2.0 output.
# Same node type and thread count as 5815 (epyc9755, 64 threads).
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --hint=nomultithread
#SBATCH --nodelist=example-node-384-1
#SBATCH --mem=200G
#SBATCH --no-requeue
#SBATCH --time=4:00:00
#SBATCH --job-name=XYlean21_regress_N8
#SBATCH --output=/nfs/work/researcher/Tcc_XY_Lean_v21_20261102/logs/regress_N8_v21-%j.out
set -euo pipefail
B=/nfs/work/researcher/Tcc_v0.0.1_20261011
X=/nfs/work/researcher/Tcc_XY_Missing_20261017
R0=/nfs/work/researcher/Tcc_XY_Lean_20261028
R=/nfs/work/researcher/Tcc_XY_Lean_v21_20261102
source "$B/env.sh"
test "$(cat "$B/code_v027/COMMIT")" = 232da369f399e6ec09574dc5f1a67df1e6352a6a
(cd "$R" && sha256sum -c lean.sha256)
export TCC_GIT_COMMIT=232da369f399e6ec09574dc5f1a67df1e6352a6a
export TCC_SOURCE_FILE="$B/code_v027/v027/Tcc_v0.0.1/src/Tcc.jl"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export XY_MEMORY_LIMIT_BYTES=$((SLURM_MEM_PER_NODE * 1024 * 1024 * 85 / 100))
export XY_KK_SOURCE_DMAX=6.8 XY_MAX_KK_L=3
J=("$JULIA" --startup-file=no --project="$TCC_PROJECT" --threads=64)
IN="$X/inputs/N8/coverage_run.toml"; O3="$B/results/ope3_20261016/N8"
REF="$R0/regress/N8/lean"; LEAN="$R/code/xy_half_lean.jl"
OUT="$R/regress/N8"; M="$OUT/merge"
test ! -e "$M" || { echo "refusing to reuse $M"; exit 2; }
mkdir -p "$M/windows"
cp -a "$REF/input_binding.toml" "$REF/segment.ckpt" "$M/"
cp -a "$REF/windows/L0.ckpt" "$REF/windows/L1.ckpt" "$M/windows/"
fail(){ echo "LEAN21_REGRESS_FAIL $*"; exit 4; }

"${J[@]}" "$LEAN" --parse-only
"${J[@]}" "$LEAN" --self-test
"${J[@]}" "$LEAN" --api-check

echo "$(date +%m-%d_%H:%M:%S) == A. windows L2-L4, stop after the k=54 partial of L2"
XY_STAGE=windows XY_WINDOW_LS=2,3,4 XY_STOP_AFTER_K=54 \
  "${J[@]}" "$LEAN" "$IN" "$M" "$O3" half 384 | tee "$OUT/stepA.log"
grep -q "LEAN_PARTIAL_STOP N=8 sector=half L=2 states=54 next_k=81" "$OUT/stepA.log" || fail "A: no clean stop at L2 k=54"
test -d "$M/windows/partial/L2_k054.ckpt" || fail "A: partial L2 k=54 missing"
test "$(ls "$M/windows/partial" | grep -c '^L2_')" = 1 || fail "A: older L2 partials not removed"
test ! -e "$M/windows/L2.ckpt" || fail "A: L2 window saved although stopped"
test ! -e "$M/windows/.solving_L2" || fail "A: lock left behind"

echo "$(date +%m-%d_%H:%M:%S) == B. rerun without stop: resume L2 from k=54, finish L2-L4"
XY_STAGE=windows XY_WINDOW_LS=2,3,4 \
  "${J[@]}" "$LEAN" "$IN" "$M" "$O3" half 384 | tee "$OUT/stepB.log"
grep -q "STAGEB_PARTIAL_RESUME L=2 states=54 k=54 next_k=81" "$OUT/stepB.log" || fail "B: L2 did not resume from k=54"
grep "STAGEB_WINDOW N=8 sector=half L=2 " "$OUT/stepB.log" | head -n 1 | grep -q "states=81 " || fail "B: first resumed L2 step is not 81 states"
grep -q "STAGEB_PRIOR_NOT_REUSED L=2" "$OUT/stepB.log" && fail "B: prior path used for L2"
grep -q "LEAN_WINDOWS_DONE N=8 sector=half L=\[2, 3, 4\]" "$OUT/stepB.log" || fail "B: windows not done"
for L in 2 3 4; do test -d "$M/windows/L$L.ckpt" || fail "B: window L$L missing"; done
test -z "$(ls -A "$M/windows/partial")" || fail "B: partials left after completion"
# The resumed steps must reproduce the uninterrupted v2.0 steps (5815) line by line in this
# node/thread setting; printed for the record, the gate below is the tolerance comparison.
grep "STAGEB_WINDOW N=8 sector=half L=[234] " "$OUT/stepA.log" "$OUT/stepB.log" | sed 's/^[^:]*://' > "$OUT/v21_window_lines.txt"
grep "STAGEB_WINDOW N=8 sector=half L=[234] " "$R0/logs/regress_N8-5815.out" | tail -n 18 > "$OUT/v20_window_lines.txt"
if cmp -s "$OUT/v20_window_lines.txt" "$OUT/v21_window_lines.txt"; then echo "LEAN21_WINDOW_LINES identical to 5815"; else echo "LEAN21_WINDOW_LINES differ from 5815 (see diff; tolerance gate decides)"; diff "$OUT/v20_window_lines.txt" "$OUT/v21_window_lines.txt" || true; fi

echo "$(date +%m-%d_%H:%M:%S) == C. KK/OPE on v2.0 L0/L1 + v2.1 L2-L4 windows"
XY_STAGE=all XY_WINDOW_LS= \
  "${J[@]}" "$LEAN" "$IN" "$M" "$O3" half 384 | tee "$OUT/stepC.log"
python3 "$X/code/verify_stageB.py" "$M"

echo "$(date +%m-%d_%H:%M:%S) == D. R1 tolerance gate: v2.0 output (5815) vs v2.1 merge"
"${J[@]}" "$R/code/lean_compare.jl" "$REF" "$M" 3 "$OUT/compare_N8_v20_v21merge.toml"

(cd "$R" && sha256sum -c lean.sha256)
echo LEAN21_REGRESS_N8_ALL_PASS
