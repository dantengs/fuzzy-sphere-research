#!/bin/bash
set -euo pipefail
ROOT=/nfs/work/researcher/Zhou_v0.0.4_N10LockedTune_20261003
export JULIA_DEPOT_PATH=$ROOT/depot:/nfs/work/researcher/LockedSO5Test_20261002/depot:/nfs/work/researcher/ZhouN12KKOPE_20261002/depot:/nfs/work/researcher/ZhouN12FreezePilot_20261001_retry2/depot:/nfs/work/researcher/Zhou_v0.0.1/depot
export JULIA_PKG_PRECOMPILE_AUTO=0 OPENBLAS_NUM_THREADS=1
cd "$ROOT/code"
sha256sum -c deployment.sha256
bash -n submit.sbatch
/cluster/releases/current/software/julia/1.11.7/bin/julia --startup-file=no --project="$ROOT/env" preflight.jl
/cluster/releases/current/software/python/3.13.15/bin/python3 release_gate.py "$ROOT"
