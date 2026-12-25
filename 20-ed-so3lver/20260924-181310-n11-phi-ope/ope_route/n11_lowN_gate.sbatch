#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodelist=example-node-384-0
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --job-name=ZhouN11LowN
#SBATCH --output=/nfs/work/researcher/ZhouOPE_N11_phi_20260924/results/lowN-%j.out
#SBATCH --error=/nfs/work/researcher/ZhouOPE_N11_phi_20260924/results/lowN-%j.err
set -euo pipefail
SOURCE=/nfs/work/researcher/Zhou_v0.0.3_so5n11_epyc64_gstar_20260924
ROOT=/nfs/work/researcher/ZhouOPE_N11_phi_20260924
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
export JULIA_DEPOT_PATH="$SOURCE/depot:/nfs/work/researcher/Zhou_v0.0.1/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export JULIA_PKG_PRECOMPILE_AUTO=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for N in 4 6; do
  time "$JULIA" --startup-file=no --project="$SOURCE/FuzzifiED.jl" --threads=8 \
    "$ROOT/scripts/n11_half_model.jl" "$N" 8 "$ROOT/results/lowN_half_N${N}.csv"
done
