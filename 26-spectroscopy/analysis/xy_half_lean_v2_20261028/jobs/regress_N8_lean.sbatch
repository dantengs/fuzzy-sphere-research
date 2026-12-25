#!/bin/bash
# R1: bitwise A/B of stageB-v2-lean against the frozen 53d551 script on N8 half, same node and threads.
# N8 is the largest N whose OPE3 half inputs (segment, L0/L1 windows, r1 edge) are still intact.
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --hint=nomultithread
#SBATCH --nodelist=example-node-384-3
#SBATCH --mem=200G
#SBATCH --no-requeue
#SBATCH --time=8:00:00
#SBATCH --job-name=XYlean_regress_N8
#SBATCH --output=/nfs/work/researcher/Tcc_XY_Lean_20261028/logs/regress_N8-%j.out
set -euo pipefail
B=/nfs/work/researcher/Tcc_v0.0.1_20261011
X=/nfs/work/researcher/Tcc_XY_Missing_20261017
R=/nfs/work/researcher/Tcc_XY_Lean_20261028
source "$B/env.sh"
test "$(cat "$B/code_v027/COMMIT")" = 232da369f399e6ec09574dc5f1a67df1e6352a6a
(cd "$X" && sha256sum -c locked_stageB.sha256)
(cd "$R" && sha256sum -c lean.sha256)
export TCC_GIT_COMMIT=232da369f399e6ec09574dc5f1a67df1e6352a6a
export TCC_SOURCE_FILE="$B/code_v027/v027/Tcc_v0.0.1/src/Tcc.jl"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export XY_MEMORY_LIMIT_BYTES=$((SLURM_MEM_PER_NODE * 1024 * 1024 * 85 / 100))
export XY_KK_SOURCE_DMAX=6.8
J=("$JULIA" --startup-file=no --project="$TCC_PROJECT" --threads=64)
TIME=(); [ -x /usr/bin/time ] && TIME=(/usr/bin/time -v)
IN="$X/inputs/N8/coverage_run.toml"; O3="$B/results/ope3_20261016/N8"
OUT="$R/regress/N8"; LEAN="$R/code/xy_half_lean.jl"
for d in ref lean selftest_native selftest_block; do
  test ! -e "$OUT/$d" || { echo "refusing to reuse $OUT/$d"; exit 2; }
done
mkdir -p "$OUT"
MEM="$OUT/memory_samples-$SLURM_JOB_ID.tsv"
( echo -e "time\tjulia_rss_kib"
  while sleep 20; do echo -e "$(date +%m-%d_%H:%M:%S)\t$(ps -C julia -o rss= | awk '{s+=$1} END{print s+0}')"; done ) > "$MEM" &
SAMPLER=$!
trap 'kill $SAMPLER 2>/dev/null || true' EXIT

"${J[@]}" "$LEAN" --parse-only
"${J[@]}" "$LEAN" --self-test
"${J[@]}" "$LEAN" --api-check

echo "$(date +%m-%d_%H:%M:%S) == 1. solver A/B (native kernel, L1) and (forced column-split kernel = N12 code path, L2)"
XY_MAX_KK_L=3 XY_LEAN_SELFTEST_L=1 XY_LEAN_SELFTEST_K=24 \
  "${J[@]}" "$LEAN" "$IN" "$OUT/selftest_native" "$O3" half 384
XY_MAX_KK_L=3 XY_LEAN_SELFTEST_L=2 XY_LEAN_SELFTEST_K=24 XY_FORCE_BLOCK_KERNEL=1 \
  "${J[@]}" "$LEAN" "$IN" "$OUT/selftest_block" "$O3" half 384

echo "$(date +%m-%d_%H:%M:%S) == 2. frozen 53d551 reference (windows L0-L5, KK L0-L4)"
${TIME[@]+"${TIME[@]}"} "${J[@]}" "$X/code/xy_half_extend.jl" "$IN" "$OUT/ref" "$O3" half 384
python3 "$X/code/verify_stageB.py" "$OUT/ref"

echo "$(date +%m-%d_%H:%M:%S) == 3. lean, split like the N12 plan: two window jobs into one directory, then KK/OPE"
XY_MAX_KK_L=3 XY_STAGE=windows XY_WINDOW_LS=0,1 \
  ${TIME[@]+"${TIME[@]}"} "${J[@]}" "$LEAN" "$IN" "$OUT/lean" "$O3" half 384
XY_MAX_KK_L=3 XY_STAGE=windows XY_WINDOW_LS=2,3,4 \
  ${TIME[@]+"${TIME[@]}"} "${J[@]}" "$LEAN" "$IN" "$OUT/lean" "$O3" half 384
XY_MAX_KK_L=3 XY_STAGE=all \
  ${TIME[@]+"${TIME[@]}"} "${J[@]}" "$LEAN" "$IN" "$OUT/lean" "$O3" half 384
python3 "$X/code/verify_stageB.py" "$OUT/lean"

echo "$(date +%m-%d_%H:%M:%S) == 4. bitwise comparison on the common range (windows L0-L4, KK/OPE L0-L3)"
"${J[@]}" "$R/code/lean_compare.jl" "$OUT/ref" "$OUT/lean" 3 "$OUT/compare_N8.toml"

kill $SAMPLER 2>/dev/null || true
echo "peak_julia_rss_GiB $(awk 'NR>1 && $2>m{m=$2} END{printf "%.2f", m/1048576}' "$MEM")"
(cd "$R" && sha256sum -c lean.sha256)
echo LEAN_REGRESS_N8_ALL_PASS
