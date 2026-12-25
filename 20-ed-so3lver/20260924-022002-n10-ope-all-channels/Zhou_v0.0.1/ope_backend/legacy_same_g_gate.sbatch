#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodelist=example-node-384-3
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --mem=96G
#SBATCH --time=04:00:00
#SBATCH --job-name=ZhouOPERef
#SBATCH --output=/nfs/work/researcher/ZhouOPE_v003_20260924/results/legacy-%j.out
#SBATCH --error=/nfs/work/researcher/ZhouOPE_v003_20260924/results/legacy-%j.err
set -euo pipefail
LEGACY=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830
ROOT=/nfs/work/researcher/ZhouOPE_v003_20260924
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
export JULIA_DEPOT_PATH="$LEGACY/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export JULIA_PKG_PRECOMPILE_AUTO=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for n in 4 6; do
  "$JULIA" --startup-file=no --project="$LEGACY/project" --threads=8 \
    "$LEGACY/project/dqcp_analysis/so5_dqcp_ope.jl" \
    --nm="$n" --states=32 --num-th=8 --u0=1.0 --v0=-0.9437 \
    --out="$ROOT/results/legacy_nm${n}_g0p9437.csv"
done
echo LEGACY_REFERENCE_COMPLETE
