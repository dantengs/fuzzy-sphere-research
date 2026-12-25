#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodelist=xeon8488c-1536-0
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --mem=0
#SBATCH --time=2-00:00:00
#SBATCH --job-name=ZhouN22XeonPH
#SBATCH --output=/nfs/work/researcher/Zhou_v0.0.1/results/n22-xeon-ph-%j.out
#SBATCH --error=/nfs/work/researcher/Zhou_v0.0.1/results/n22-xeon-ph-%j.err
set -euo pipefail
ROOT=/nfs/work/researcher/Zhou_v0.0.1
export JULIA_DEPOT_PATH="$ROOT/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export JULIA_PKG_PRECOMPILE_AUTO=0
export OPENBLAS_NUM_THREADS=16
export ZHOU_BLAS_THREADS=16
export OMP_NUM_THREADS=1
cd "$ROOT"
/usr/bin/time -v -o "$ROOT/results/n22-xeon-ph-rss-${SLURM_JOB_ID}.txt" \
  /cluster/releases/current/software/julia/1.11.7/bin/julia \
  --startup-file=no --project="$ROOT/upstream/FuzzifiED.jl" --threads=64 \
  "$ROOT/scripts/run_ising.jl" 22 3.16 10 particle_hole_even \
  "$ROOT/results/n22_xeon_ph.toml"
