#!/bin/bash
# R3 gate of stageB-v2.2-lean (2026-11-06): cheap window certificate on N8 half.
# Starts from the v2.0.0 R1 output (job 5815, regress/N8/lean): binding, segment and L0/L1 windows are
# copied into fresh directories, then v2.2
#   A1. solves L2-L4 with 4 extra states and XY_STOP_AFTER_K=54: stops after the k=54 partial (58 states);
#   A2. resumes and finishes L2-L4; every saved window must be certified by kind=extra_states;
#   A3. runs KK/OPE; verify_stageB and the R1 tolerance gate against v2.0 (5815) must pass;
#   B.  solves L2-L4 again with XY_EXTRA_STATES=0 (deflated check at XY_COMPLEMENT_TOL=1e-6); its
#       margins must agree with A's within 1e-6.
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
#SBATCH --job-name=XYlean22_regress_N8
#SBATCH --output=/nfs/work/researcher/Tcc_XY_Lean_v22_20261106/logs/regress_N8_v22-%j.out
set -euo pipefail
B=/nfs/work/researcher/Tcc_v0.0.1_20261011
X=/nfs/work/researcher/Tcc_XY_Missing_20261017
R0=/nfs/work/researcher/Tcc_XY_Lean_20261028
R=/nfs/work/researcher/Tcc_XY_Lean_v22_20261106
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
OUT="$R/regress/N8"; M="$OUT/merge"; MD="$OUT/deflated"
for d in "$M" "$MD"; do
  test ! -e "$d" || { echo "refusing to reuse $d"; exit 2; }
  mkdir -p "$d/windows"
  cp -a "$REF/input_binding.toml" "$REF/segment.ckpt" "$d/"
  cp -a "$REF/windows/L0.ckpt" "$REF/windows/L1.ckpt" "$d/windows/"
done
fail(){ echo "LEAN22_REGRESS_FAIL $*"; exit 4; }
t(){ date +%m-%d_%H:%M:%S; }

"${J[@]}" "$LEAN" --parse-only
"${J[@]}" "$LEAN" --self-test
"${J[@]}" "$LEAN" --api-check

echo "$(t) == A1. windows L2-L4 with 4 extra states, stop after the k=54 partial of L2"
XY_STAGE=windows XY_WINDOW_LS=2,3,4 XY_STOP_AFTER_K=54 \
  "${J[@]}" "$LEAN" "$IN" "$M" "$O3" half 384 | tee "$OUT/stepA1.log"
grep -q "LEAN_PARTIAL_STOP N=8 sector=half L=2 states=58 next_k=81" "$OUT/stepA1.log" || fail "A1: no clean stop at L2 k=54 (58 states)"
test -d "$M/windows/partial/L2_k054.ckpt" || fail "A1: partial L2 k=54 missing"
test ! -e "$M/windows/L2.ckpt" || fail "A1: L2 window saved although stopped"
test ! -e "$M/windows/.solving_L2" || fail "A1: lock left behind"

echo "$(t) == A2. resume L2 from k=54, finish L2-L4"
XY_STAGE=windows XY_WINDOW_LS=2,3,4 \
  "${J[@]}" "$LEAN" "$IN" "$M" "$O3" half 384 | tee "$OUT/stepA2.log"
grep -q "STAGEB_PARTIAL_RESUME L=2 states=58 k=54 next_k=81" "$OUT/stepA2.log" || fail "A2: L2 did not resume from k=54"
grep -q "LEAN_WINDOWS_DONE N=8 sector=half L=\[2, 3, 4\]" "$OUT/stepA2.log" || fail "A2: windows not done"
for L in 2 3 4; do test -d "$M/windows/L$L.ckpt" || fail "A2: window L$L missing"; done
test -z "$(ls -A "$M/windows/partial")" || fail "A2: partials left after completion"
test "$(grep -c 'STAGEB_CERTIFICATE L=[234] kind=extra_states' "$OUT/stepA2.log")" -ge 3 || fail "A2: not every window certified by extra states"
grep -q "kind=deflated_complement" "$OUT/stepA2.log" && fail "A2: a deflated complement solve was still run"

echo "$(t) == A3. KK/OPE on v2.0 L0/L1 + v2.2 L2-L4 windows"
XY_STAGE=all XY_WINDOW_LS= \
  "${J[@]}" "$LEAN" "$IN" "$M" "$O3" half 384 | tee "$OUT/stepA3.log"
python3 "$X/code/verify_stageB.py" "$M"
"${J[@]}" "$R/code/lean_compare.jl" "$REF" "$M" 3 "$OUT/compare_N8_v20_v22.toml"

echo "$(t) == B. windows L2-L4 with the deflated check at tol 1e-6"
XY_STAGE=windows XY_WINDOW_LS=2,3,4 XY_EXTRA_STATES=0 XY_COMPLEMENT_TOL=1e-6 \
  "${J[@]}" "$LEAN" "$IN" "$MD" "$O3" half 384 | tee "$OUT/stepB.log"
grep "STAGEB_CERTIFICATE" "$OUT/stepA2.log" > "$OUT/cert_extra.txt"
grep "STAGEB_CERTIFICATE" "$OUT/stepB.log" > "$OUT/cert_deflated.txt"
python3 - "$OUT/cert_extra.txt" "$OUT/cert_deflated.txt" <<'PY' || fail "B: margins differ"
import re,sys
rd=lambda p:{int(m[1]):(m[2],float(m[3])) for m in re.finditer(r"L=(\d+) kind=(\S+) margin=(\S+)",open(p).read())}
a,b=rd(sys.argv[1]),rd(sys.argv[2])
assert sorted(a)==sorted(b)==[2,3,4],(a,b)
for L in a:
    print(f"L{L} extra_states margin {a[L][1]!r}  deflated(1e-6) margin {b[L][1]!r}  diff {abs(a[L][1]-b[L][1]):.3e}")
    assert a[L][0]=="extra_states" and b[L][0]=="deflated_complement" and abs(a[L][1]-b[L][1])<=1e-6 and min(a[L][1],b[L][1])>1e-5
PY

(cd "$R" && sha256sum -c lean.sha256)
echo LEAN22_REGRESS_N8_ALL_PASS
