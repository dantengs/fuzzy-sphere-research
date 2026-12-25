#!/bin/bash
# Pure-blind step 1 driver (local Git Bash).  Sends step1_cluster.sh (with the no-window exporter embedded) base64-encoded,
# receives the tar stream, extracts it under step1/reexport and runs step1_compare.py.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
OUT="$ROOT/step1"
PY="/e/CodeXFiles/fuzzy sphere计算事务/N12_blind_dual_gate_20261025/.venv/Scripts/python.exe"
test ! -e "$OUT/step1_reexport.tar" || { echo "refusing: $OUT/step1_reexport.tar exists"; exit 3; }
mkdir -p "$OUT"
NOWIN=$(base64 -w0 "$ROOT/scripts/export_stageB_nowin.jl")
sed "s|__NOWIN_B64__|$NOWIN|" "$ROOT/scripts/step1_cluster.sh" > "$OUT/step1_cluster_sent.sh"
B64=$(base64 -w0 "$OUT/step1_cluster_sent.sh")
ssh -o BatchMode=yes ResearchCluster "echo $B64 | base64 -d | bash" > "$OUT/step1_reexport.tar" 2> "$OUT/step1_cluster.log"
grep -q STEP1_CLUSTER_DONE "$OUT/step1_cluster.log"
mkdir -p "$OUT/reexport"
tar -C "$OUT/reexport" -xf "$OUT/step1_reexport.tar"
"$PY" -X utf8 -B "$ROOT/scripts/step1_compare.py" "$OUT/reexport" "$OUT/consistency.csv"
