#!/bin/bash
# N12 half sector, low-L stage B (formal): KK (sources L0-L1, targets L0-L2) and full-Q OPE (L0-L1)
# on the v2.0.0 windows 5821 (L0, L1) and 5824 (L2, 183 states).  Xeon variant of
# Tcc_XY_Lean_20261028/jobs/N12_half_lowL_kkope.sbatch: identical except 96 CPUs / 96 Julia threads
# (xeon8474c / xeon8488c have 96 physical cores), plus a sha check of the L2 payload before Julia starts.
#   sbatch --nodelist=xeon8474c-512-1 N12_half_lowL_kkope_xeon96.sbatch
# 2026-11-11: user approved xeon8474c-512-1 with --mem=500G.  Expected peak ~380-390 GB (worst ~420 GB)
# at the L1->L2 KK edge: fixed ~67 GB + L1 window 83.2 GB + L2 window 205.6 GB + ~24 GB image buffers
# (scaled from the 6436 prelim81 run, peak 264 GB with an 81-state L2).
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=96
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --mem=500G
#SBATCH --nodelist=xeon8474c-512-1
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
# 5824 payload sha (sha256.txt written by the job, 2026-11-11 10:22)
test "$(cat "$OUT/windows/L2.ckpt/sha256.txt")" = 0018b79d00a4e9b4a16b0699727113f166d2c2449829fe766091101ec2676e15
MEM="$R/logs/N12_half_kkope-$SLURM_JOB_ID.mem.tsv"
( echo -e "time\tjulia_rss_kib\tnode_avail_kib"
  while sleep 60; do echo -e "$(date +%m-%d_%H:%M)\t$(ps -C julia -o rss= | awk '{s+=$1} END{print s+0}')\t$(awk '/MemAvailable/{print $2}' /proc/meminfo)"; done ) > "$MEM" &
SAMPLER=$!
trap 'kill $SAMPLER 2>/dev/null || true' EXIT
"$JULIA" --startup-file=no --project="$TCC_PROJECT" --threads=96 --heap-size-hint="$HINT" \
  "$R/code/xy_half_lean.jl" "$IN" "$OUT" "$O3" half 384
python3 "$X/code/verify_stageB.py" "$OUT"
# Record the 5824 complement margin (stored in the payload, never printed by v2.0); read-only, ~200 GB load.
"$JULIA" --startup-file=no --project="$TCC_PROJECT" --threads=8 -e \
  'include(ENV["TCC_SOURCE_FILE"]); using .Tcc; w=Tcc._checked_load(ARGS[1]); println("L2_INDEPENDENT_MIN_MARGIN ", w.independent_min_margin, " states=", length(w.energy), " DeltaTop_E=", maximum(w.energy))' \
  "$OUT/windows/L2.ckpt" || echo "L2_MARGIN_READ_FAILED (non-fatal)"
kill $SAMPLER 2>/dev/null || true
echo "peak_julia_rss_GiB $(awk 'NR>1 && $2>m{m=$2} END{printf "%.1f", m/1048576}' "$MEM")"
(cd "$R" && sha256sum -c lean.sha256)
echo LEAN_N12_KKOPE_PASS
