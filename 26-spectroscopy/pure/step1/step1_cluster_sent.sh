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
IyBibGluZF9wZF9waXBlbGluZSB2MC4zLjAgKHB1cmUtYmxpbmQgbm8td2luZG93IHZhcmlhbnQsIHYwLjYuMCkg4oCUIHJlYWQtb25seSBleHBvcnRlciBmb3Igc3RhZ2VCIHNlY3RvcnMgKGhhbGYtaW50ZWdlciB3aW5kb3dzLCAoMSwxKSBleHRlbmRlZCB3aW5kb3dzKQojIElucHV0IDogPHN0YWdlQiBkaXI+IGUuZy4gLi4uL1RjY19YWV9NaXNzaW5nXzIwMjYxMDE3L3N0YWdlQi9oYWxmL04xMAojIE91dHB1dDogPG91dD4vc3RhZ2VCX21ldGEuanNvbiAgKyAgPG91dD4vYmluLyouZjY0CiMgICB3aW5kb3dzL0wqLmNrcHQgOiBlbmVyZ2llcyBhbmQgZXZlcnkgcGVyLXN0YXRlIG51bWVyaWMgdmVjdG9yIChDMiwgcGFyaXR5IGxhYmVscywgcmVzaWR1YWxzKTsgdmVjdG9ycyBOT1QgZXhwb3J0ZWQKIyAgIGtrL2VkZ2VzLyouY2twdCA6IGdlbmVyYXRvciBvdmVybGFwcyBPMSxPMiBbbnQsbnNdLCBpbWFnZSBncmFtIFsyLDIsbnNdIChzYW1lIGxheW91dCBhcyBleHBvcnRfa2suamwpCiMgICBray9MKi5ja3B0ICAgICAgOiBwcm9kdWN0aW9uIEtLIG1vZGVzIChsYWJlbCwgQzIsIFAsIHBzZWcsIGVuZXJneSwgSzIsIGNvZWZmIG92ZXIgd2luZG93IHN0YXRlcykKIyAgIGVkZ2VzLyouY2twdCAgICA6IGluc2VydGlvbiBlZGdlcyBvdmVybGFwc19wIFtudCwgbnNdIChzb3VyY2VzID0gcHJvZHVjdGlvbiBzb3VyY2UgbW9kZXMsIHNjb2xzKQp1c2luZyBTZXJpYWxpemF0aW9uLCBTSEEKbG9hZChwKSA9IGRlc2VyaWFsaXplKGpvaW5wYXRoKHAsICJwYXlsb2FkLmpscyIpKQpmdW5jdGlvbiBqZXNjKHMpCiAgICBpbyA9IElPQnVmZmVyKCkKICAgIGZvciBjIGluIHN0cmluZyhzKQogICAgICAgIGlmIGMgPT0gJyInOyBwcmludChpbywgIlxcXCIiKQogICAgICAgIGVsc2VpZiBjID09ICdcXCc7IHByaW50KGlvLCAiXFxcXCIpCiAgICAgICAgZWxzZWlmIGMgPT0gJ1xuJzsgcHJpbnQoaW8sICJcXG4iKQogICAgICAgIGVsc2VpZiBjID09ICdccic7IHByaW50KGlvLCAiXFxyIikKICAgICAgICBlbHNlaWYgYyA9PSAnXHQnOyBwcmludChpbywgIlxcdCIpCiAgICAgICAgZWxzZWlmIGMgPCAnICc7IHByaW50KGlvLCAiXFx1IiwgbHBhZChzdHJpbmcoVUludDE2KGMpLCBiYXNlPTE2KSwgNCwgJzAnKSkKICAgICAgICBlbHNlOyBwcmludChpbywgYyk7IGVuZAogICAgZW5kCiAgICBTdHJpbmcodGFrZSEoaW8pKQplbmQKZnVuY3Rpb24gancoaW8sIHgpCiAgICBpZiB4ID09PSBub3RoaW5nOyBwcmludChpbywgIm51bGwiKQogICAgZWxzZWlmIHggaXNhIEJvb2w7IHByaW50KGlvLCB4ID8gInRydWUiIDogImZhbHNlIikKICAgIGVsc2VpZiB4IGlzYSBJbnRlZ2VyOyBwcmludChpbywgeCkKICAgIGVsc2VpZiB4IGlzYSBBYnN0cmFjdEZsb2F0OyBpc2Zpbml0ZSh4KSA/IHByaW50KGlvLCByZXByKEZsb2F0NjQoeCkpKSA6IHByaW50KGlvLCAibnVsbCIpCiAgICBlbHNlaWYgeCBpc2EgQWJzdHJhY3RTdHJpbmcgfHwgeCBpc2EgU3ltYm9sOyBwcmludChpbywgIlwiIiwgamVzYyh4KSwgIlwiIikKICAgIGVsc2VpZiB4IGlzYSBBYnN0cmFjdERpY3QKICAgICAgICBwcmludChpbywgInsiKTsgZiA9IHRydWUKICAgICAgICBmb3IgKGssIHYpIGluIHg7IGYgfHwgcHJpbnQoaW8sICIsIik7IGYgPSBmYWxzZTsgcHJpbnQoaW8sICJcIiIsIGplc2MoayksICJcIjoiKTsgancoaW8sIHYpOyBlbmQ7IHByaW50KGlvLCAifSIpCiAgICBlbHNlaWYgeCBpc2EgTmFtZWRUdXBsZTsgancoaW8sIERpY3Qoc3RyaW5nKGspID0+IGdldGZpZWxkKHgsIGspIGZvciBrIGluIGtleXMoeCkpKQogICAgZWxzZWlmIHggaXNhIEFic3RyYWN0VmVjdG9yIHx8IHggaXNhIFR1cGxlCiAgICAgICAgcHJpbnQoaW8sICJbIik7IGZvciAoaSwgdikgaW4gZW51bWVyYXRlKHgpOyBpID4gMSAmJiBwcmludChpbywgIiwiKTsgancoaW8sIHYpOyBlbmQ7IHByaW50KGlvLCAiXSIpCiAgICBlbHNlOyBwcmludChpbywgIlwiIiwgamVzYyhmaXJzdChyZXByKHgpLCAyMDApKSwgIlwiIik7IGVuZAplbmQKd2JpbihwYXRoLCBhcnJzKSA9IChvcGVuKHBhdGgsICJ3IikgZG8gaW87IGZvciBhIGluIGFycnM7IHdyaXRlKGlvLCBGbG9hdDY0LihhKSk7IGVuZDsgZW5kOyBieXRlczJoZXgob3BlbihzaGEyNTYsIHBhdGgpKSkKZnVuY3Rpb24gbWFpbihzcmMsIG91dCkKICAgIG1rcGF0aChqb2lucGF0aChvdXQsICJiaW4iKSk7IG1ldGEgPSBEaWN0e1N0cmluZyxBbnl9KCJleHBvcnRlciIgPT4gImJsaW5kX3BkX3BpcGVsaW5lL2V4cG9ydF9zdGFnZUIgdjAuMy4wIiwgInNvdXJjZV9kaXIiID0+IHNyYykKICAgIGZvciBmIGluICgic3RhZ2VCX21hbmlmZXN0LnRvbWwiLCAiaW5wdXRfYmluZGluZy50b21sIiwgInZhbGlkYXRpb24uanNvbiIpCiAgICAgICAgcCA9IGpvaW5wYXRoKHNyYywgZik7IGlzZmlsZShwKSAmJiAobWV0YVtmICogIl9zaGEyNTYiXSA9IGJ5dGVzMmhleChvcGVuKHNoYTI1NiwgcCkpOyBtZXRhW2ZdID0gcmVhZChwLCBTdHJpbmcpKQogICAgZW5kCiAgICAjIHB1cmUtYmxpbmQgcmUtZXhwb3J0ICh2MC42LjApOiB3aW5kb3dzIGFyZSBOT1QgcmVhZCAodGhleSBhcmUgb24gSEREIGZvciBONy0xMSk7IGV2ZXJ5dGhpbmcgZWxzZSBpcyB1bmNoYW5nZWQKICAgIEtFID0gQW55W10KICAgIGZvciBmIGluIHNvcnQocmVhZGRpcihqb2lucGF0aChzcmMsICJrayIsICJlZGdlcyIpKSkKICAgICAgICBlID0gbG9hZChqb2lucGF0aChzcmMsICJrayIsICJlZGdlcyIsIGYpKTsgbnMgPSBsZW5ndGgoZS5zb3VyY2VfRSk7IG50ID0gbGVuZ3RoKGUudGFyZ2V0X0UpCiAgICAgICAgYiA9IGpvaW5wYXRoKG91dCwgImJpbiIsICJra18iICogcmVwbGFjZShmLCAiLmNrcHQiID0+ICIiKSAqICIuZjY0IikKICAgICAgICBoID0gd2JpbihiLCBbZS5vdmVybGFwc1sxXSwgZS5vdmVybGFwc1syXSwgZS5pbWFnZV9ncmFtXSkKICAgICAgICBkID0gRGljdHtTdHJpbmcsQW55fShzdHJpbmcoaykgPT4gZ2V0ZmllbGQoZSwgaykgZm9yIGsgaW4ga2V5cyhlKSBpZiAhKGdldGZpZWxkKGUsIGspIGlzYSBBYnN0cmFjdE1hdHJpeCB8fCBnZXRmaWVsZChlLCBrKSBpc2EgQWJzdHJhY3RBcnJheXs8OkFueSwzfSB8fCBrID09IDpvdmVybGFwcykpCiAgICAgICAgZFsibnMiXSA9IG5zOyBkWyJudCJdID0gbnQ7IGRbImJpbiJdID0gcmVscGF0aChiLCBvdXQpOyBkWyJiaW5fc2hhMjU2Il0gPSBoOyBkWyJuYW1lIl0gPSByZXBsYWNlKGYsICIuY2twdCIgPT4gIiIpCiAgICAgICAgcHVzaCEoS0UsIGQpCiAgICBlbmQKICAgIG1ldGFbImtrX2VkZ2VzIl0gPSBLRQogICAgS00gPSBEaWN0e1N0cmluZyxBbnl9KCkKICAgIGZvciBmIGluIHNvcnQocmVhZGRpcihqb2lucGF0aChzcmMsICJrayIpKSkKICAgICAgICBlbmRzd2l0aChmLCAiLmNrcHQiKSB8fCBjb250aW51ZQogICAgICAgIHggPSBsb2FkKGpvaW5wYXRoKHNyYywgImtrIiwgZikpCiAgICAgICAgS01bcmVwbGFjZShmLCAiLmNrcHQiID0+ICIiKV0gPSBEaWN0KCJMIiA9PiB4LkwsICJ0aHJlc2hvbGQiID0+IHgudGhyZXNob2xkLCAic291cmNlX3NoYSIgPT4geC5zb3VyY2Vfc2hhLAogICAgICAgICAgICAiY2FsaWJyYXRpb24iID0+IERpY3QoImNvZWZmaWNpZW50cyIgPT4geC5jYWxpYnJhdGlvbi5jb2VmZmljaWVudHMsICJhbHBoYSIgPT4geC5jYWxpYnJhdGlvbi5hbHBoYSwgIkUwIiA9PiB4LmNhbGlicmF0aW9uLkUwKSwKICAgICAgICAgICAgIm1vZGVzIiA9PiBbRGljdChzdHJpbmcoaykgPT4gZ2V0ZmllbGQobSwgaykgZm9yIGsgaW4ga2V5cyhtKSkgZm9yIG0gaW4geC5tb2Rlc10pCiAgICBlbmQKICAgIG1ldGFbImtrX21vZGVzIl0gPSBLTQogICAgSUUgPSBBbnlbXQogICAgZm9yIGYgaW4gc29ydChyZWFkZGlyKGpvaW5wYXRoKHNyYywgImVkZ2VzIikpKQogICAgICAgIHggPSBsb2FkKGpvaW5wYXRoKHNyYywgImVkZ2VzIiwgZikpOyBudCwgbnMgPSBzaXplKHgub3ZlcmxhcHNbMV0pCiAgICAgICAgYiA9IGpvaW5wYXRoKG91dCwgImJpbiIsICJvcGVfIiAqIHgubmFtZSAqICIuZjY0Iik7IGggPSB3YmluKGIsIHgub3ZlcmxhcHMpCiAgICAgICAgcHVzaCEoSUUsIERpY3QoIm5hbWUiID0+IHgubmFtZSwgInBhcnRzIiA9PiBsZW5ndGgoeC5vdmVybGFwcyksICJudCIgPT4gbnQsICJucyIgPT4gbnMsICJzY29scyIgPT4geC5zY29scywKICAgICAgICAgICAgICAgICAgICAgICAiaWRlbnRpdHkiID0+IHguaWRlbnRpdHksICJiaW4iID0+IHJlbHBhdGgoYiwgb3V0KSwgImJpbl9zaGEyNTYiID0+IGgpKQogICAgZW5kCiAgICBtZXRhWyJvcGVfZWRnZXMiXSA9IElFCiAgICBvcGVuKGlvIC0+IGp3KGlvLCBtZXRhKSwgam9pbnBhdGgob3V0LCAic3RhZ2VCX21ldGEuanNvbiIpLCAidyIpCiAgICBwcmludGxuKCJleHBvcnRlZCB3aW5kb3dzPXNraXBwZWQga2tfZWRnZXM9IiwgbGVuZ3RoKEtFKSwgIiBra19tb2RlX3NldHM9IiwgbGVuZ3RoKEtNKSwgIiBvcGVfZWRnZXM9IiwgbGVuZ3RoKElFKSwgIiAtPiAiLCBvdXQpCmVuZAptYWluKEFSR1NbMV0sIEFSR1NbMl0pCg==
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
