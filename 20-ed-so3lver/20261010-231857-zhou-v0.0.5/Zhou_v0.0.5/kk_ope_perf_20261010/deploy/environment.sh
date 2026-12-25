#!/bin/bash
export ROOT=/nfs/work/researcher/Zhou005_KKOPE_Perf_20261010
export SOURCE_ROOT=/nfs/work/researcher/Zhou005_N12Extended_20261010
export JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
export PYTHON=/cluster/releases/current/software/python/3.13.15/bin/python3
export JULIA_DEPOT_PATH=$ROOT/depot:$SOURCE_ROOT/depot:/nfs/work/researcher/Zhou005_N12Gstar_20261008/depot:/nfs/work/researcher/Zhou004_N12Resume3064_20261006/depot:/nfs/work/researcher/ZhouN12KKOPE_20261002_cpu/depot:/nfs/work/researcher/ZhouN12KKOPE_20261002/depot:/nfs/work/researcher/ZhouN12FreezePilot_20261001_retry2/depot:/nfs/work/researcher/Zhou_v0.0.1/depot
export JULIA_PKG_PRECOMPILE_AUTO=0 OMP_NUM_THREADS=1
export PYTHONPATH=/nfs/work/researcher/ZhouN12KKOPE_20261002/runtime/python_deps
export REFERENCE_CODE=$SOURCE_ROOT/reference/code
export TUNED_REFERENCE_CODE=$REFERENCE_CODE POSTPROCESS_MODULE_DIR=$REFERENCE_CODE
export BENCH_INPUTS=/nfs/work/researcher/Zhou004_CPU_ALLOC_AB_20261005/inputs
