#!/bin/bash
# N12 half sector, low-L stage B (KK sources L0-L1, raw windows L0-L2), window part.
# Xeon variant of N12_half_lowL_windows.sbatch (v2.0.0): identical except 96 CPUs / 96 Julia threads,
# because xeon8474c/xeon8488c have 96 physical cores and --cpus-per-task=128 with nomultithread is rejected.
#   XY_WINDOW_LS=2 sbatch --export=ALL --nodelist=xeon8488c-1536-0 --mem=1400G N12_half_lowL_windows_xeon96.sbatch
# The first job to start writes the shared segment.ckpt (copy of the 3663 half segment).
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=96
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --no-requeue
#SBATCH --time=7-00:00:00
#SBATCH --job-name=XYlean_N12_half_win
#SBATCH --output=/nfs/work/researcher/Tcc_XY_Lean_20261028/logs/N12_half_win-%j.out
set -euo pipefail
: "${XY_WINDOW_LS:?set XY_WINDOW_LS (e.g. 0,1 or 2) with --export}"
: "${SLURM_MEM_PER_NODE:?submit with an explicit --mem}"
B=/nfs/work/researcher/Tcc_v0.0.1_20261011
R=/nfs/work/researcher/Tcc_XY_Lean_20261028
source "$B/env.sh"
test "$(cat "$B/code_v027/COMMIT")" = 232da369f399e6ec09574dc5f1a67df1e6352a6a
(cd "$R" && sha256sum -c lean.sha256)
grep -q LEAN_REGRESS_N8_ALL_PASS "$R"/logs/regress_N8-*.out || { echo "R1 regression has not passed"; exit 3; }
export TCC_GIT_COMMIT=232da369f399e6ec09574dc5f1a67df1e6352a6a
export TCC_SOURCE_FILE="$B/code_v027/v027/Tcc_v0.0.1/src/Tcc.jl"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export XY_MEMORY_LIMIT_BYTES=$((SLURM_MEM_PER_NODE * 1024 * 1024 * 85 / 100))
export XY_KK_SOURCE_DMAX=6.8 XY_MAX_KK_L=1 XY_STAGE=windows
HINT=$((SLURM_MEM_PER_NODE * 90 / 100))M
IN="$B/results/supp_v0116_20261012/N12/coverage_run.toml"
O3="$B/results/ope3_20261012/N12"
OUT="$R/stageB/half/N12"
mkdir -p "$OUT" "$R/logs"
MEM="$R/logs/N12_half_win-$SLURM_JOB_ID.mem.tsv"
( echo -e "time\tjulia_rss_kib\tnode_avail_kib"
  while sleep 60; do echo -e "$(date +%m-%d_%H:%M)\t$(ps -C julia -o rss= | awk '{s+=$1} END{print s+0}')\t$(awk '/MemAvailable/{print $2}' /proc/meminfo)"; done ) > "$MEM" &
SAMPLER=$!
trap 'kill $SAMPLER 2>/dev/null || true' EXIT
"$JULIA" --startup-file=no --project="$TCC_PROJECT" --threads=96 --heap-size-hint="$HINT" \
  "$R/code/xy_half_lean.jl" "$IN" "$OUT" "$O3" half 384
kill $SAMPLER 2>/dev/null || true
echo "peak_julia_rss_GiB $(awk 'NR>1 && $2>m{m=$2} END{printf "%.1f", m/1048576}' "$MEM")"
(cd "$R" && sha256sum -c lean.sha256)
echo "LEAN_N12_WINDOWS_PASS L=$XY_WINDOW_LS"
