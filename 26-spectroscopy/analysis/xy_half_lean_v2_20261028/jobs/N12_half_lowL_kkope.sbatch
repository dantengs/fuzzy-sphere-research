#!/bin/bash
# N12 half sector, low-L stage B: KK (sources L0-L1, targets L0-L2) and full-Q OPE (L0-L1) on the
# windows written by N12_half_lowL_windows.sbatch.  Submit with --dependency=afterok:<A01>:<A2>.
# DRAFT 2026-10-28: submit only after R1 (regress_N8_lean) passes and the user approves.
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=128
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --mem=480G
#SBATCH --no-requeue
#SBATCH --time=3-00:00:00
#SBATCH --job-name=XYlean_N12_half_kkope
#SBATCH --output=/nfs/work/researcher/Tcc_XY_Lean_20261028/logs/N12_half_kkope-%j.out
set -euo pipefail
B=/nfs/work/researcher/Tcc_v0.0.1_20261011
X=/nfs/work/researcher/Tcc_XY_Missing_20261017
R=/nfs/work/researcher/Tcc_XY_Lean_20261028
source "$B/env.sh"
test "$(cat "$B/code_v027/COMMIT")" = 232da369f399e6ec09574dc5f1a67df1e6352a6a
(cd "$R" && sha256sum -c lean.sha256)
export TCC_GIT_COMMIT=232da369f399e6ec09574dc5f1a67df1e6352a6a
export TCC_SOURCE_FILE="$B/code_v027/v027/Tcc_v0.0.1/src/Tcc.jl"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export XY_MEMORY_LIMIT_BYTES=$((SLURM_MEM_PER_NODE * 1024 * 1024 * 85 / 100))
export XY_KK_SOURCE_DMAX=6.8 XY_MAX_KK_L=1 XY_STAGE=all XY_WINDOW_LS=
HINT=$((SLURM_MEM_PER_NODE * 90 / 100))M
IN="$B/results/supp_v0116_20261012/N12/coverage_run.toml"
O3="$B/results/ope3_20261012/N12"
OUT="$R/stageB/half/N12"
for L in 0 1 2; do test -d "$OUT/windows/L$L.ckpt" || { echo "missing window L$L"; exit 3; }; done
MEM="$R/logs/N12_half_kkope-$SLURM_JOB_ID.mem.tsv"
( echo -e "time\tjulia_rss_kib\tnode_avail_kib"
  while sleep 60; do echo -e "$(date +%m-%d_%H:%M)\t$(ps -C julia -o rss= | awk '{s+=$1} END{print s+0}')\t$(awk '/MemAvailable/{print $2}' /proc/meminfo)"; done ) > "$MEM" &
SAMPLER=$!
trap 'kill $SAMPLER 2>/dev/null || true' EXIT
"$JULIA" --startup-file=no --project="$TCC_PROJECT" --threads=128 --heap-size-hint="$HINT" \
  "$R/code/xy_half_lean.jl" "$IN" "$OUT" "$O3" half 384
python3 "$X/code/verify_stageB.py" "$OUT"
kill $SAMPLER 2>/dev/null || true
echo "peak_julia_rss_GiB $(awk 'NR>1 && $2>m{m=$2} END{printf "%.1f", m/1048576}' "$MEM")"
(cd "$R" && sha256sum -c lean.sha256)
echo LEAN_N12_KKOPE_PASS
