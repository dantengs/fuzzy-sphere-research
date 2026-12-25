#!/bin/bash
set -euo pipefail
ROOT=/nfs/work/researcher/Zhou005_KKOPE_Perf_20261010
SOURCE=/nfs/work/researcher/Zhou005_N12Extended_20261010
test ! -e "$ROOT"
mkdir -p "$ROOT"/{benchmark,deploy,receipts,results,telemetry,depot}
cp -a "$SOURCE/FuzzifiED.jl" "$ROOT/FuzzifiED.jl"
printf '%s\n' "$SOURCE" > "$ROOT/receipts/source_root.txt"
