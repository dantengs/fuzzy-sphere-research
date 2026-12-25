#!/bin/bash
# N12 half sector -> blind pipeline inputs (blind_v9).  Read-only on the Stage B result of job 7219.
#   0. identity checks (code shas, Tcc commit, L2 payload sha, 7219 xy_blocks_raw sha);
#   1. smoke test: export_stageB.jl on the lean-v2 N8 regression output (format check of lean checkpoints);
#   2. export_stageB.jl on N12 half  -> out/exportB/half/N12         (loads L0-L2 windows, L2 = 205.6 GB);
#   3. xy_half_rawtarget_v2.jl, XY_RAWTARGET_LMAX=1 -> out/rawtarget/half/N12  (OPE onto the full raw L0/L1 windows;
#      6 edges, gate: projection onto the production targets reproduces the 7219 edges to 1e-10);
#   4. production rows = 7219 xy_blocks_raw.csv; tarball + sha256.
# Codes are byte copies of the ones used for N5-11 (export_stageB.jl 724d78ec, rawtarget v2 5b25091a = the N11 run 5327).
# imagenorm is not regenerated: blindpd uses it only for sizes without raw-target edges (ope_exact.py:307).
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=96
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --mem=400G
#SBATCH --nodelist=xeon8474c-512-1
#SBATCH --no-requeue
#SBATCH --time=1-00:00:00
#SBATCH --job-name=blindv9_N12half_export
#SBATCH --output=/nfs/work/researcher/Tcc_blindv9_N12half_20261112/logs/export-%j.out
set -euo pipefail
B=/nfs/work/researcher/Tcc_v0.0.1_20261011
W=/nfs/work/researcher/Tcc_blindv9_N12half_20261112
S=/nfs/work/researcher/Tcc_XY_Lean_20261028/stageB/half/N12
N8=/nfs/work/researcher/Tcc_XY_Lean_20261028/regress/N8/ref
OUT=$W/out
source "$B/env.sh"
test "$(cat "$B/code_v027/COMMIT")" = 232da369f399e6ec09574dc5f1a67df1e6352a6a
(cd "$W" && sha256sum -c export.sha256)
export TCC_GIT_COMMIT=232da369f399e6ec09574dc5f1a67df1e6352a6a
export TCC_SOURCE_FILE="$B/code_v027/v027/Tcc_v0.0.1/src/Tcc.jl"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 XY_IMAGE_BYTES=16e9 XY_RAWTARGET_LMAX=1
test "$(cat "$S/windows/L2.ckpt/sha256.txt")" = 0018b79d00a4e9b4a16b0699727113f166d2c2449829fe766091101ec2676e15
test "$(sha256sum "$S/xy_blocks_raw.csv" | cut -c1-64)" = be898b542fe657a526835ec1aaf241ce06e71dd94fdf213784e960c78fb6a44a
grep -q '"status": "ALL_PASS"' "$S/validation.json"
for d in "$OUT/exportB/half/N12" "$OUT/rawtarget/half/N12" "$OUT/smoke_N8"; do test ! -e "$d" || { echo "refusing: $d exists"; exit 3; }; done
mkdir -p "$OUT/exportB/half" "$OUT/rawtarget/half" "$OUT/production_rows/half/N12"
MEM="$W/logs/export-$SLURM_JOB_ID.mem.tsv"
( echo -e "time_node_clock\tjulia_rss_kib\tnode_avail_kib"
  while sleep 60; do echo -e "$(date +%m-%d_%H:%M)\t$(ps -C julia -o rss= | awk '{s+=$1} END{print s+0}')\t$(awk '/MemAvailable/{print $2}' /proc/meminfo)"; done ) > "$MEM" &
SAMPLER=$!
trap 'kill $SAMPLER 2>/dev/null || true' EXIT
T=""; test -x /usr/bin/time && T="/usr/bin/time -f %e_s_%M_KB"
echo "JOB_START $(date -Is) $(hostname)"

# 1. smoke test on the lean-v2 N8 regression output (small; same exporter, same Julia as N5-11)
$T "$JULIA" --startup-file=no "$W/code/export_stageB.jl" "$N8" "$OUT/smoke_N8/exportB_half_N8"   && echo "SMOKE_N8_EXPORT_DONE $(date -Is)" || echo "SMOKE_N8_EXPORT_FAILED (non-fatal; N12 export below is the real test)"

# 2. Stage B export (windows energies + per-state labels, KK edges, KK modes, OPE edges; no vectors)
$T "$JULIA" --startup-file=no "$W/code/export_stageB.jl" "$S" "$OUT/exportB/half/N12"
cp "$S/xy_blocks_raw.csv" "$OUT/exportB/half/N12/xy_blocks_raw_production.csv"
echo "EXPORT_STAGEB_N12_DONE $(date -Is)"

# 3. raw-target OPE edges, ranks 0..1 (the 7219 OPE stops at L1)
$T "$JULIA" --startup-file=no --project="$TCC_PROJECT" --threads=96 "$W/code/xy_half_rawtarget_v2.jl" \
   "$B/results/supp_v0116_20261012/N12/coverage_run.toml" "$S" "$B/results/ope3_20261012/N12" "$OUT/rawtarget/half/N12" half
grep -q 'status = "done"' "$OUT/rawtarget/half/N12/rawtarget_manifest.toml"
echo "RAWTARGET_N12_DONE $(date -Is)"

# 4. production rows and packing
cp "$S/xy_blocks_raw.csv" "$S/stageB_manifest.toml" "$S/validation.json" "$OUT/production_rows/half/N12/"
kill $SAMPLER 2>/dev/null || true
echo "peak_julia_rss_GiB $(awk 'NR>1 && $2>m{m=$2} END{printf "%.1f", m/1048576}' "$MEM")"
cd "$OUT" && tar czf "$W/blindv9_N12half_inputs.tgz" exportB rawtarget/half/N12/export rawtarget/half/N12/rawtarget_manifest.toml production_rows smoke_N8
sha256sum "$W/blindv9_N12half_inputs.tgz" | tee "$W/blindv9_N12half_inputs.tgz.sha256"; ls -l "$W/blindv9_N12half_inputs.tgz"
(cd "$W" && sha256sum -c export.sha256)
echo "BLINDV9_N12HALF_EXPORT_PASS $(date -Is)"
