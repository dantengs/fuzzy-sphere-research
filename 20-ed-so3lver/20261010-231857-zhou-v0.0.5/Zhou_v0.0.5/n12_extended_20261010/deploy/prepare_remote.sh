#!/bin/bash
set -euo pipefail
ROOT=/nfs/work/researcher/Zhou005_N12Extended_20261010
SOURCE=/nfs/work/researcher/Zhou005_N12Gstar_20261008
test -f "$SOURCE/results/final_summary.json"
test ! -e "$ROOT"
mkdir -p "$ROOT"/{primary,ope,deploy,receipts,inputs,results,telemetry,depot,reference/code,reference/receipts}
cp -a "$SOURCE/FuzzifiED.jl" "$ROOT/FuzzifiED.jl"
cp -a "$SOURCE/results/full_post" "$ROOT/inputs/full_post"
cp -a "$SOURCE/results/current_kk" "$ROOT/inputs/current_kk"
cp "$SOURCE/results/final_summary.json" "$SOURCE/results/complete_independent_audit.json" "$ROOT/inputs/"
printf '%s\n' "$SOURCE" > "$ROOT/receipts/source_root.txt"
