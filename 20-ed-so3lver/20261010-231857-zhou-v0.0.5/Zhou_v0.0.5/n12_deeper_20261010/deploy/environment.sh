#!/bin/bash
ROOT=/nfs/work/researcher/Zhou005_N12Deeper_20261010
BASE=/nfs/work/researcher/Zhou005_N12Gstar_20261008
export ROOT BASE
export JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
export PYTHON=/cluster/releases/current/software/python/3.13.15/bin/python3
export JULIA_DEPOT_PATH=$ROOT/depot:$BASE/depot:/nfs/work/researcher/Zhou004_N12Resume3064_20261006/depot:/nfs/work/researcher/ZhouN12KKOPE_20261002_cpu/depot:/nfs/work/researcher/ZhouN12KKOPE_20261002/depot:/nfs/work/researcher/ZhouN12FreezePilot_20261001_retry2/depot:/nfs/work/researcher/Zhou_v0.0.1/depot
export JULIA_PKG_PRECOMPILE_AUTO=0 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=24
export PYTHONPATH=/nfs/work/researcher/ZhouN12KKOPE_20261002/runtime/python_deps
export TUNED_RECEIPT=$ROOT/reference/receipts/selected_g.json
export TUNED_POSTPROCESS_PROFILE=$ROOT/profile.toml
export TUNED_REFERENCE_CODE=$ROOT/reference/code POSTPROCESS_MODULE_DIR=$ROOT/reference/code
