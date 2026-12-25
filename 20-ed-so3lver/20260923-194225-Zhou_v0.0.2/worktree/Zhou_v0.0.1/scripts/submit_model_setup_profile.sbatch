#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodelist=example-node-384-4
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=256
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --mem=32G
#SBATCH --time=00:30:00
#SBATCH --job-name=ZhouModelProfile
#SBATCH --output=/nfs/work/researcher/Zhou_v0.0.2_n22_20260923/results/model-profile-%j.out
#SBATCH --error=/nfs/work/researcher/Zhou_v0.0.2_n22_20260923/results/model-profile-%j.err
set -euo pipefail
ROOT=/nfs/work/researcher/Zhou_v0.0.2_n22_20260923
PACKAGE="$ROOT/FuzzifiED_channel.jl"
export JULIA_DEPOT_PATH="$ROOT/depot:/nfs/work/researcher/Zhou_v0.0.1/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export JULIA_PKG_PRECOMPILE_AUTO=0
export OPENBLAS_NUM_THREADS=16
export OMP_NUM_THREADS=1
for workers in 64 256; do
  echo "PROFILE_START JULIA_THREADS=$workers"
  python3 "$ROOT/launch_physical_cores.py" \
    /cluster/releases/current/software/julia/1.11.7/bin/julia \
    --startup-file=no --project="$PACKAGE" --threads="$workers" \
    "$ROOT/profile_ising_n22_model_setup.jl"
done
