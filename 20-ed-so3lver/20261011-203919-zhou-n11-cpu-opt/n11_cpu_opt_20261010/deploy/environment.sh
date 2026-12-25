#!/bin/bash
export ROOT=/nfs/work/researcher/Zhou005_N11CPUOpt_20261010
export JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
export PYTHON=/cluster/releases/current/software/python/3.13.15/bin/python3
export FUZZIFIED_PROJECT=$ROOT/FuzzifiED.jl
export JULIA_DEPOT_PATH=$ROOT/depot:/nfs/work/researcher/Zhou005_N12Gstar_20261008/depot:/nfs/work/researcher/Zhou004_N12Resume3064_20261006/depot:/nfs/work/researcher/ZhouN12KKOPE_20261002_cpu/depot:/nfs/work/researcher/ZhouN12KKOPE_20261002/depot:/nfs/work/researcher/ZhouN12FreezePilot_20261001_retry2/depot:/nfs/work/researcher/Zhou_v0.0.1/depot
export PYTHONPATH=/nfs/work/researcher/ZhouN12KKOPE_20261002/runtime/python_deps
export JULIA_PKG_PRECOMPILE_AUTO=0 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=32
export LOWN_N4_SOURCE=/nfs/work/researcher/ZhouN12KKOPE_20261002/smoke/integer_n4
export LOWN_N6_SOURCE=/nfs/work/researcher/Zhou005_N12Gstar_20261008/smoke/integer_N6
