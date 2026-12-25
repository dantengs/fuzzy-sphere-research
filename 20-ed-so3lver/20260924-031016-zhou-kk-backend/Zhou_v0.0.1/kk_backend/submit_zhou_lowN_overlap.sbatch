#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodelist=example-node-384-2
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G
#SBATCH --time=04:00:00
#SBATCH --job-name=ZhouKKLowNOverlap
#SBATCH --output=/nfs/work/researcher/Zhou_v0.0.3_kk_backend_20260924/zhou-lowN-%j.out
#SBATCH --error=/nfs/work/researcher/Zhou_v0.0.3_kk_backend_20260924/zhou-lowN-%j.err
set -euo pipefail
BASE=/nfs/work/researcher/Zhou_v0.0.3_kk_backend_20260924
PKG=/nfs/work/researcher/Zhou_v0.0.3_so5n10_20260923/FuzzifiED.jl
export JULIA_DEPOT_PATH=/nfs/work/researcher/Zhou_v0.0.3_so5n10_20260923/depot:/nfs/work/researcher/Zhou_v0.0.1/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
sha256sum "$BASE/gate_zhou_lowN_overlap.jl" "$BASE/gate_fock_redq.jl"
/cluster/releases/current/software/julia/1.11.7/bin/julia --startup-file=no --project="$PKG" --threads=16 "$BASE/gate_zhou_lowN_overlap.jl"
