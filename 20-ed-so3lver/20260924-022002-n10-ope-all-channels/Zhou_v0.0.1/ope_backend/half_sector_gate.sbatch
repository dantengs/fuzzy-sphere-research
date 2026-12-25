#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodelist=example-node-384-3
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --mem=64G
#SBATCH --time=04:00:00
#SBATCH --job-name=ZhouHalfOPEGate
#SBATCH --output=/nfs/work/researcher/ZhouOPE_v003_20260924/results/half-gate-%j.out
#SBATCH --error=/nfs/work/researcher/ZhouOPE_v003_20260924/results/half-gate-%j.err
set -euo pipefail
SOURCE=/nfs/work/researcher/Zhou_v0.0.3_so5n10_20260923
ROOT=/nfs/work/researcher/ZhouOPE_v003_20260924
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
export JULIA_DEPOT_PATH="$SOURCE/depot:/nfs/work/researcher/Zhou_v0.0.1/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export JULIA_PKG_PRECOMPILE_AUTO=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
mkdir -p "$ROOT/results/half_sector"
for n in 4 6; do
  /usr/bin/time -f "HALF_GATE_COST N=$n wall_s=%e max_rss_kib=%M user_cpu_s=%U system_cpu_s=%S" \
  "$JULIA" --startup-file=no --project="$SOURCE/FuzzifiED.jl" --threads=8 \
    "$ROOT/scripts/half_sector_probe.jl" "$n" 8 \
    "$ROOT/results/half_sector/half_sector_n${n}_g0p9437.csv"
done
echo HALF_GATES_COMPLETE
