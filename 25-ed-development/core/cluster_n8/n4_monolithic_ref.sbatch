#!/bin/bash
# Monolithic N=4 reference for the staged-pipeline equivalence check.
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --hint=nomultithread
#SBATCH --threads-per-core=1
#SBATCH --mem=0
#SBATCH --time=00:30:00
set -euo pipefail
DEPLOY=/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/deployments/round2_20260915
OUT=/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/results/n4_monolithic_reference
rm -rf "$OUT"; mkdir -p $OUT
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
export JULIA_DEPOT_PATH=$DEPLOY/depot JULIA_PKG_PRECOMPILE_AUTO=0
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 JULIA_EXCLUSIVE=0
srun --exact --ntasks=1 --cpus-per-task=8 --cpu-bind=cores $JULIA --startup-file=no --compiled-modules=no --threads=8 --gcthreads=1 --project=$DEPLOY $DEPLOY/experiments/n8_pipeline.jl o5 4 $OUT > $OUT/run.log 2>&1
date -u > $OUT/COMPLETE
