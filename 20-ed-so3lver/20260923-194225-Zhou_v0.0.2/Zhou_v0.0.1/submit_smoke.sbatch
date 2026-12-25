#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodelist=example-node-384-3
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#SBATCH --job-name=ZhouSmoke
#SBATCH --output=/nfs/work/researcher/Zhou_v0.0.1/results/smoke-%j.out
#SBATCH --error=/nfs/work/researcher/Zhou_v0.0.1/results/smoke-%j.err
set -euo pipefail
ROOT=/nfs/work/researcher/Zhou_v0.0.1
export JULIA_DEPOT_PATH="$ROOT/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export JULIA_PKG_PRECOMPILE_AUTO=0
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
cd "$ROOT"
/cluster/releases/current/software/julia/1.11.7/bin/julia \
  --startup-file=no --project="$ROOT/upstream/FuzzifiED.jl" --threads=4 \
  "$ROOT/scripts/run_ising.jl" 6 3.153 2 none "$ROOT/results/n6_smoke.toml"
