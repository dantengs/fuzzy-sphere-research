#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodelist=example-node-384-2
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --mem=96G
#SBATCH --time=00:20:00
#SBATCH --job-name=QTDensityN4
#SBATCH --output=/nfs/work/researcher/ZhouTensorOPE_v003_20260924/results/density-n4-%j.out
#SBATCH --error=/nfs/work/researcher/ZhouTensorOPE_v003_20260924/results/density-n4-%j.err
set -euo pipefail
ROOT=/nfs/work/researcher/ZhouTensorOPE_v003_20260924
FREEZE=/nfs/work/researcher/Zhou_v0.0.3_so5n10_20260923
export JULIA_DEPOT_PATH="$FREEZE/depot:/nfs/work/researcher/Zhou_v0.0.1/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export JULIA_PKG_PRECOMPILE_AUTO=0 OPENBLAS_NUM_THREADS=8 OMP_NUM_THREADS=1
export DQCP_K_SOURCE=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/project/dqcp_k_projection/dqcp_k_projection.jl
export ZHOU_HALF_PROBE=/nfs/work/researcher/ZhouOPE_v003_20260924/scripts/half_sector_probe.jl
sha256sum "$ROOT/scripts/tensor_n4_density_factors.jl"
/usr/bin/time -v /cluster/releases/current/software/julia/1.11.7/bin/julia \
 --startup-file=no --project="$FREEZE/FuzzifiED.jl" --threads=16 \
 "$ROOT/scripts/tensor_n4_density_factors.jl"
