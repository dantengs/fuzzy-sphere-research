#!/bin/bash
#SBATCH --job-name=ising-ground-ed5
#SBATCH --partition=normal
#SBATCH --constraint=epyc9755
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
set -eu
umask 077
base=/scratch/researcher/ising_af_gk_v3_20261220_ops/fuzzified
export JULIA_DEPOT_PATH="$base/depot-r4" JULIA_LOAD_PATH="@:@stdlib"
export JULIA_PKG_OFFLINE=true JULIA_PKG_PRECOMPILE_AUTO=0
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
exec "$base/runtime/julia-1.11.7/bin/julia" --startup-file=no --history-file=no \
    --compiled-modules=no --threads=1 --project="$base/project-r4" "$1/ground.jl" "$2" "$3"
