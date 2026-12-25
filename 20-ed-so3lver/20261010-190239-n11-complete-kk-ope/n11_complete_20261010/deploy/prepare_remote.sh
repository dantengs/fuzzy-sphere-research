#!/bin/bash
set -euo pipefail
ROOT=/nfs/work/researcher/Zhou005_N11Complete_20261010
test ! -e "$ROOT"
mkdir -p "$ROOT"/{audit,production,ope,deploy,review,inputs,results,receipts,checkpoints,depot,telemetry,smoke}
cp -a /nfs/work/researcher/Zhou005_N12Gstar_20261008/FuzzifiED.jl "$ROOT/FuzzifiED.jl"
cp /nfs/work/researcher/Zhou_v005_ParallelTune_20261006/results/benchmark_verification.json "$ROOT/inputs/stable_benchmark_verification.json"
cp /nfs/work/researcher/Zhou_v005_ParallelTune_20261006/results/release_profile.json "$ROOT/inputs/stable_release_profile.json"
test "$(cat /nfs/work/researcher/Zhou_v0.0.3_so5n11_epyc64_gstar_20260924/checkpoints/n11_gstar_k40/run.ckpt/sha256.txt)" = 3df36f5b44a20455875ad66504a65a50770adcbbfe7c2f4365f5d46ee754b3f2
test "$(cat /nfs/work/researcher/Zhou_v0.0.3_so5n11_epyc64_gstar_20260924/checkpoints/n11_gstar_k40/segment_spaces.ckpt/sha256.txt)" = 1c502da9c71827746a4a3783976461554b0010bfabdd373b5dc812e5cecd8cb5
echo "N11_NEW_OUTPUT_ROOT_READY $ROOT UTC=$(date -u +%FT%TZ)"
