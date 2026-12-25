#!/bin/bash
# N12 half sector, raw window L2 with stageB-v2.1-lean partial checkpoints (insurance for 5824).
# Solves L2 into its own directory and stops cleanly once the partial window with >= XY_STOP_AFTER_K
# states is saved (default 81).  Rerunning this script (or a larger-memory variant) on the same
# directory with XY_STOP_AFTER_K=0 resumes from the last partial and finishes L2.
# The segment.ckpt of the v2.0 N12 directory is copied first, so basis_sha matches and the final
# L2 window can be combined with the v2.0 L0/L1 windows of 5821.
#   sbatch --nodelist=example-node-384-1 --mem=360G --dependency=afterok:<R2> N12_half_L2_partial.sbatch
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=128
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --no-requeue
#SBATCH --time=7-00:00:00
#SBATCH --job-name=XYlean21_N12_L2
#SBATCH --output=/nfs/work/researcher/Tcc_XY_Lean_v21_20261102/logs/N12_half_L2-%j.out
set -euo pipefail
: "${SLURM_MEM_PER_NODE:?submit with an explicit --mem}"
STOP=${XY_STOP_AFTER_K:-81}
B=/nfs/work/researcher/Tcc_v0.0.1_20261011
R0=/nfs/work/researcher/Tcc_XY_Lean_20261028
R=/nfs/work/researcher/Tcc_XY_Lean_v21_20261102
source "$B/env.sh"
test "$(cat "$B/code_v027/COMMIT")" = 232da369f399e6ec09574dc5f1a67df1e6352a6a
(cd "$R" && sha256sum -c lean.sha256)
grep -q LEAN21_REGRESS_N8_ALL_PASS "$R"/logs/regress_N8_v21-*.out || { echo "R2 regression has not passed"; exit 3; }
export TCC_GIT_COMMIT=232da369f399e6ec09574dc5f1a67df1e6352a6a
export TCC_SOURCE_FILE="$B/code_v027/v027/Tcc_v0.0.1/src/Tcc.jl"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export XY_MEMORY_LIMIT_BYTES=$((SLURM_MEM_PER_NODE * 1024 * 1024 * 85 / 100))
export XY_KK_SOURCE_DMAX=6.8 XY_MAX_KK_L=1 XY_STAGE=windows XY_WINDOW_LS=2 XY_STOP_AFTER_K=$STOP
HINT=$((SLURM_MEM_PER_NODE * 90 / 100))M
IN="$B/results/supp_v0116_20261012/N12/coverage_run.toml"
O3="$B/results/ope3_20261012/N12"
OUT="$R/stageB/half/N12_L2"
mkdir -p "$OUT" "$R/logs"
if [ ! -e "$OUT/segment.ckpt" ]; then
  rm -rf "$OUT/segment.ckpt.copying"
  cp -a "$R0/stageB/half/N12/segment.ckpt" "$OUT/segment.ckpt.copying"
  S="$OUT/segment.ckpt.copying"
  test "$(sha256sum < "$S/payload.jls" | awk '{print $1}')" = "$(tr -d '[:space:]' < "$S/sha256.txt")" \
    || { echo "segment copy checksum mismatch"; exit 5; }
  mv "$OUT/segment.ckpt.copying" "$OUT/segment.ckpt"
fi
cmp -s "$OUT/segment.ckpt/sha256.txt" "$R0/stageB/half/N12/segment.ckpt/sha256.txt" || { echo "segment differs from the v2.0 N12 directory"; exit 5; }
MEM="$R/logs/N12_half_L2-$SLURM_JOB_ID.mem.tsv"
( echo -e "time\tjulia_rss_kib\tnode_avail_kib"
  while sleep 60; do echo -e "$(date +%m-%d_%H:%M)\t$(ps -C julia -o rss= | awk '{s+=$1} END{print s+0}')\t$(awk '/MemAvailable/{print $2}' /proc/meminfo)"; done ) > "$MEM" &
SAMPLER=$!
trap 'kill $SAMPLER 2>/dev/null || true' EXIT
LOG="$R/logs/N12_half_L2-$SLURM_JOB_ID.julia.out"
"$JULIA" --startup-file=no --project="$TCC_PROJECT" --threads=128 --heap-size-hint="$HINT" \
  "$R/code/xy_half_lean.jl" "$IN" "$OUT" "$O3" half 384 | tee "$LOG"
kill $SAMPLER 2>/dev/null || true
echo "peak_julia_rss_GiB $(awk 'NR>1 && $2>m{m=$2} END{printf "%.1f", m/1048576}' "$MEM")"
(cd "$R" && sha256sum -c lean.sha256)
ls -la "$OUT/windows" "$OUT/windows/partial" 2>/dev/null || true
if grep -q LEAN_PARTIAL_STOP "$LOG"; then
  echo "LEAN21_N12_L2_PARTIAL_STOP stop_after_k=$STOP"
elif [ -d "$OUT/windows/L2.ckpt" ]; then
  echo "LEAN21_N12_L2_WINDOW_PASS"
else
  echo "LEAN21_N12_L2_UNKNOWN_END"; exit 6
fi
