#!/bin/bash
# After fullQ job 5813 (JOB_ALL_PASS): export its insertion-operator edges for the blind OPE step (read-only on
# the fullQ output) and pack the N12 OPE input.  Light (deserialise ~15 small checkpoints); run on the login node.
#   bash post_fullq_export.sh 5813
set -euo pipefail
JOB=$1
B=/nfs/work/researcher/Tcc_v0.0.1_20261011
P=$B/review/n12_mainchain_blind_20261028
F=$B/results/fullQ_mainchain_20261028/N12
X=$P/ope_export/N12
grep -q JOB_ALL_PASS "$P/fullq-$JOB.out" || { echo "FAIL fullQ job $JOB has no JOB_ALL_PASS"; exit 1; }
test -f "$F/run_manifest.toml" && test -f "$F/xy_blocks_raw.csv" || { echo "FAIL fullQ output incomplete"; exit 1; }
test ! -e "$X" || { echo "FAIL $X exists"; exit 1; }
EXP=/nfs/work/researcher/blind_pd_20261021/code/export_ope_edges.jl
test "$(sha256sum $EXP | cut -c1-16)" = "8f854cfde7129bdf" || { echo "FAIL exporter sha"; exit 1; }
source $B/env.sh
mkdir -p "$X"
$JULIA --startup-file=no --project=$TCC_PROJECT $EXP "$F" "$X"
for g in run_manifest.toml xy_blocks_raw.csv export_verification.toml; do test -f "$F/$g" && cp -p "$F/$g" "$X/"; done
grep -E '^(status|rows|expected_rows|run|parity_sha256|source_capture_gate|full_Q_probe_gate|profile_presence_gate) ' "$F/run_manifest.toml"
cd "$P/ope_export" && tar czf N12_ope_export.tgz N12 && sha256sum N12_ope_export.tgz | tee N12_ope_export.tgz.sha256
echo POST_FULLQ_EXPORT_DONE
