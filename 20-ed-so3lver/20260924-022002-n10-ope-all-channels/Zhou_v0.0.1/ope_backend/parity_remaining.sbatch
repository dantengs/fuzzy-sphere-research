#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodelist=example-node-384-3
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --job-name=ZhouOPEParity18
#SBATCH --output=/nfs/work/researcher/ZhouOPE_v003_20260924/results/parity-extra-%j.out
#SBATCH --error=/nfs/work/researcher/ZhouOPE_v003_20260924/results/parity-extra-%j.err
set -euo pipefail
SOURCE=/nfs/work/researcher/Zhou_v0.0.3_so5n10_20260923
ROOT=/nfs/work/researcher/ZhouOPE_v003_20260924
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
export JULIA_DEPOT_PATH="$SOURCE/depot:/nfs/work/researcher/Zhou_v0.0.1/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export JULIA_PKG_PRECOMPILE_AUTO=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for pair in s1_s1 s2_s2; do
  "$JULIA" --startup-file=no --project="$SOURCE/FuzzifiED.jl" --threads=8 \
    "$ROOT/scripts/parity_probe.jl" 10 "$SOURCE/checkpoints/n10_g0p9437_k32" \
    "$pair" "$ROOT/results/parity_n10_${pair}.csv"
done
echo PARITY_REMAINING_COMPLETE
