#!/bin/bash
ROOT=/nfs/work/researcher/Zhou_v005_ParallelTune_20261006
export JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
export PYTHON=/cluster/releases/current/software/python/3.13.15/bin/python3
export JULIA_DEPOT_PATH=$ROOT/depot:/nfs/work/researcher/Zhou004_CPU_ALLOC_AB_20261005/depot:/nfs/work/researcher/Zhou_v0.0.4_N10LockedTune_20261003/depot:/nfs/work/researcher/LockedSO5Test_20261002/depot:/nfs/work/researcher/ZhouN12KKOPE_20261002/depot:/nfs/work/researcher/Zhou_v0.0.1/depot
export JULIA_PKG_PRECOMPILE_AUTO=0 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export PYTHONPATH=/nfs/work/researcher/ZhouN12KKOPE_20261002/runtime/python_deps
