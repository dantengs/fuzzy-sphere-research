#!/bin/bash
export ROOT=/nfs/work/researcher/Zhou005_N11Complete_20261010
export FROZEN_SPECTRUM=/nfs/work/researcher/Zhou_v0.0.3_so5n11_epyc64_gstar_20260924/checkpoints/n11_gstar_k40
export FROZEN_KK=/nfs/work/researcher/ZhouN11KKFollowup_20260927
export ATLAS=/nfs/work/researcher/ZhouOPE_N11FullAtlas_20260924/results
export JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
export PYTHON=/cluster/releases/current/software/python/3.13.15/bin/python3
export JULIA_DEPOT_PATH=$ROOT/depot:/nfs/work/researcher/Zhou005_N12Gstar_20261008/depot:/nfs/work/researcher/Zhou004_N12Resume3064_20261006/depot:/nfs/work/researcher/ZhouN12KKOPE_20261002_cpu/depot:/nfs/work/researcher/ZhouN12KKOPE_20261002/depot:/nfs/work/researcher/ZhouN12FreezePilot_20261001_retry2/depot:/nfs/work/researcher/Zhou_v0.0.1/depot
export PYTHONPATH=/nfs/work/researcher/ZhouN12KKOPE_20261002/runtime/python_deps
export JULIA_PKG_PRECOMPILE_AUTO=0 OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=32
export N11_BUILD_NATIVE=8 N11_BUILD_BLAS=32 N11_ACTION_THREADS=64
