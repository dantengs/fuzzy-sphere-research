#!/bin/bash
set -euo pipefail
ROOT=/nfs/work/researcher/ZhouN12FreezePilot_20261001_retry2
PKG=/nfs/work/researcher/Zhou_v0.0.3_so5n11_epyc64_gstar_20260924/FuzzifiED.jl
export JULIA_DEPOT_PATH=$ROOT/depot:/nfs/work/researcher/Zhou_v0.0.3_so5n11_epyc64_gstar_20260924/depot:/nfs/work/researcher/Zhou_v0.0.1/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot
export JULIA_PKG_PRECOMPILE_AUTO=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export ZHOU_UPSTREAM_ARCHIVE=/nfs/work/researcher/Zhou_v0.0.1/upstream/FuzzifiED-877d1403f97a7044645af48df5caa8cd0e211a8a.tar.gz
export PILOT_OUT=$ROOT/checkpoints/n12_g0p9753477137817606_k10
cd "$ROOT/code"
sha256sum -c deployment.sha256
bash -n submit_n12.sbatch
python3 -m py_compile launch_xeon96_physical.py monitor_n12_resource.py
/cluster/releases/current/software/julia/1.11.7/bin/julia --startup-file=no --project="$PKG" --threads=1 preflight.jl
