#!/bin/bash
set -euo pipefail
ROOT=/nfs/work/researcher/Zhou005_N12Gstar_20261008
test ! -e "$ROOT"
mkdir -p "$ROOT"/{code,deploy,inputs,results,receipts,checkpoints,depot,telemetry,smoke}
cp -a /nfs/work/researcher/Zhou004_N12Resume3064_20261006/FuzzifiED.jl "$ROOT/FuzzifiED.jl"
cp -al /nfs/work/researcher/ZhouN12KKOPE_20261002_cpu/inputs/source "$ROOT/inputs/integer_basis_origin"
cp -al /nfs/work/researcher/Zhou004_N12Resume3064_20261006/inputs/half "$ROOT/inputs/half_basis_origin"
cp /nfs/work/researcher/Zhou_v005_ParallelTune_20261006/results/N12_scan/selected_g.json "$ROOT/inputs/selected_g.json"
mkdir -p "$ROOT/inputs/lowN"
cp -al /nfs/work/researcher/ZhouN12KKOPE_20261002/smoke/integer_n4 "$ROOT/inputs/lowN/integer_N4"
cp -al /nfs/work/researcher/ZhouN12KKOPE_20261002/smoke/half/N4 "$ROOT/inputs/lowN/half_N4"
cp -al /nfs/work/researcher/Zhou004_N12Resume3064_20261006/inputs/lowN/N6 "$ROOT/inputs/lowN/half_N6"
cp -al /nfs/work/researcher/ZhouN12LockedTuning_20261002/smoke/source_n6 "$ROOT/inputs/lowN/integer_N6"
echo "NEW_GSTAR_LAYOUT_READY $ROOT"
