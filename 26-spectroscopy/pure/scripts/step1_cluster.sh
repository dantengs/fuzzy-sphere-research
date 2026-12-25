#!/bin/bash
# Pure-blind step 1 (login node, read-only on every production directory).
# Re-exports KK / fullQ-OPE / stageB(KK, OPE, modes) into a private RAM directory under /dev/shm, prints the sha256 of
# the production files that are compared file-by-file, streams everything as a tar to stdout and deletes the RAM
# directory.  Nothing is written anywhere else on the cluster.  Logs go to stderr.
# Usage (from the local side):  ssh ResearchCluster 'bash -s' < this_script  > step1_reexport.tar   (sent base64-encoded)
set -euo pipefail
umask 077
J=/cluster/releases/current/software/julia/1.11.7/bin/julia
C=/nfs/work/researcher/blind_pd_20261021/code
R=/nfs/work/researcher/Tcc_v0.0.1_20261011/results
X=/nfs/work/researcher/Tcc_XY_Missing_20261017
V9=/nfs/work/researcher/Tcc_blindv9_N12half_20261112/out
T=$(mktemp -d /dev/shm/pureblind_step1_XXXXXX)
trap 'rm -rf "$T"' EXIT
log() { echo "[$(date -Is)] $*" >&2; }
log "host $(hostname) tmp $T"
# exporter identity (byte copies used for the local exports)
echo "e5098cdd7868e43b871b02dbacbc87ee7b6add936aa7dd18ea410dc0c0e34dfa  $C/export_kk.jl
92450e6e006f5d5cc8ca430af198d548920820e48c6367db2049f233a7960c9b  $C/export_kk_v035.jl
8f854cfde7129bdf0a6262cbc69b8eda83d9a5eab0574e0a4d5275897c9581e7  $C/export_ope_edges.jl
724d78ece41c3cdbf75fbc2e2ad6d410fd98015d36fdcf43ef7c10da33cafd34  $C/export_stageB.jl" | sha256sum -c - >&2
"$J" --version >&2
mkdir -p "$T/code"; cp "$C"/export_kk.jl "$C"/export_kk_v035.jl "$C"/export_ope_edges.jl "$C"/export_stageB.jl "$T/code/"
base64 -d > "$T/code/export_stageB_nowin.jl" <<'B64'
__NOWIN_B64__
B64
sha256sum "$T/code/"* > "$T/code/SHA256SUMS"
JJ="$J --startup-file=no --threads=1"
# ---- KK (Tcc run directories)
for n in 5 6 7 8 9 10; do $JJ "$T/code/export_kk.jl" "$R/supp_v027_20261016/N$n" "$T/kk/N$n" >&2; done
$JJ "$T/code/export_kk.jl" "$R/supp_v0116_20261012/N11" "$T/kk/N11" >&2
$JJ "$T/code/export_kk_v035.jl" "$R/supp_v0116_20261012/N12" "$T/kk/N12" >&2
log "KK done"
# ---- fullQ insertion edges
for n in 5 6 7 8 9 10 11; do $JJ "$T/code/export_ope_edges.jl" "$X/fullQ/N$n" "$T/ope/N$n" >&2; done
$JJ "$T/code/export_ope_edges.jl" "$R/fullQ_mainchain_20261028/N12" "$T/ope/N12" >&2
log "OPE done"
# ---- stageB: full exporter where every window is on SSD (half N5, N6; 11 N5, N6), no-window variant otherwise
for n in 5 6; do $JJ "$T/code/export_stageB.jl" "$X/stageB/half/N$n" "$T/stageB/half/N$n" >&2; done
for n in 7 8 9 10; do $JJ "$T/code/export_stageB_nowin.jl" "$X/stageB/half/N$n" "$T/stageB/half/N$n" >&2; done
$JJ "$T/code/export_stageB_nowin.jl" "$X/resource_changes/N11_L4raw_KK3_256c_20261020/output" "$T/stageB/half/N11" >&2
for n in 5 6; do $JJ "$T/code/export_stageB.jl" "$X/stageB/11/N$n" "$T/stageB/11/N$n" >&2; done
$JJ "$T/code/export_stageB_nowin.jl" "$X/stageB/11/N7" "$T/stageB/11/N7" >&2
log "stageB done"
# ---- sha256 of production files compared file by file (no copies)
{
  # amendment 1 (2026-11-12, user-approved): the N10 parity / ope3 directories are named N10_L4
  for n in 5 6 7 8 9 10; do
    d="N$n"; [ "$n" = 10 ] && d="N10_L4"
    sha256sum "$R/parity_20261016/$d/parity.csv" "$R/ope3_20261016/$d/ope3.toml" "$R/supp_v027_20261016/N$n/coverage_run.toml"
  done
  for n in 11 12; do
    sha256sum "$R/parity_20261013/N$n/parity.csv" "$R/ope3_20261012/N$n/ope3.toml" "$R/supp_v0116_20261012/N$n/coverage_run.toml"
  done
  for n in 5 6 7 8 9 10 11; do sha256sum "$X/fullQ/N$n/xy_blocks_raw.csv"; done
  sha256sum "$R/fullQ_mainchain_20261028/N12/xy_blocks_raw.csv"
  for n in 5 6 7 8 9 10; do sha256sum "$X/stageB/half/N$n/xy_blocks_raw.csv"; done
  sha256sum "$X/resource_changes/N11_L4raw_KK3_256c_20261020/output/xy_blocks_raw.csv"
  sha256sum /nfs/work/researcher/Tcc_XY_Lean_20261028/stageB/half/N12/xy_blocks_raw.csv
  for n in 5 6 7; do sha256sum "$X/stageB/11/N$n/xy_blocks_raw.csv"; done
  for n in 5 6 7 8 9 10 11; do (cd "$X/rawtarget_20261022/half/N$n/export" && find . -type f -print0 | sort -z | xargs -0 sha256sum | sed "s|  \./|  RAWTARGET_N$n/|"); done
  (cd "$V9/rawtarget/half/N12/export" && find . -type f -print0 | sort -z | xargs -0 sha256sum | sed "s|  \./|  RAWTARGET_N12/|")
  (cd "$V9/exportB/half/N12" && find . -type f -print0 | sort -z | xargs -0 sha256sum | sed "s|  \./|  V9EXPORT_N12/|")
  sha256sum /nfs/work/researcher/Tcc_v0.0.1_20261011/review/a1_bound_20261022/imgnorm_v2.csv
} > "$T/cluster_sha256.txt"
log "sha listing done ($(wc -l < "$T/cluster_sha256.txt") lines)"
tar -C "$T" -cf - .
log "STEP1_CLUSTER_DONE"
