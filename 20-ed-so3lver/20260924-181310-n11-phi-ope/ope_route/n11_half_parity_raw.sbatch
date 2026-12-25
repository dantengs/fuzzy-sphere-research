#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodelist=example-node-384-3
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --mem=96G
#SBATCH --time=04:00:00
#SBATCH --job-name=ZhouN11HalfP
#SBATCH --output=/nfs/work/researcher/ZhouOPE_N11_phi_20260924/results/parity-half-%j.out
#SBATCH --error=/nfs/work/researcher/ZhouOPE_N11_phi_20260924/results/parity-half-%j.err
set -euo pipefail
SOURCE=/nfs/work/researcher/Zhou_v0.0.3_so5n11_epyc64_gstar_20260924
ROOT=/nfs/work/researcher/ZhouOPE_N11_phi_20260924
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
export JULIA_DEPOT_PATH="$SOURCE/depot:/nfs/work/researcher/Zhou_v0.0.1/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export JULIA_PKG_PRECOMPILE_AUTO=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/usr/bin/time -f 'PARITY_HALF_COST wall_s=%e max_rss_kib=%M user_cpu_s=%U system_cpu_s=%S' \
  "$JULIA" --startup-file=no --project="$SOURCE/FuzzifiED.jl" --threads=16 \
  "$ROOT/scripts/n11_half_parity_raw.jl" "$ROOT/checkpoints/n11_half_weight11" \
  "${ELL:?export ELL}" "$ROOT/results/n11_half_parity_raw_L${ELL}.csv"
