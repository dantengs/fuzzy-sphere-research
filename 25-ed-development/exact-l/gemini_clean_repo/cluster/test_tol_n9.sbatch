#!/bin/bash
#SBATCH --job-name=tol_n9_test
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --time=01:00:00
#SBATCH --partition=normal
#SBATCH --nodelist=example-node-1536-0
#SBATCH --output=/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/deployments/gemini_n2b/tol_n9_%j.out
#SBATCH --error=/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/deployments/gemini_n2b/tol_n9_%j.err

set -e
export JULIA_DEPOT_PATH=/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/deployments/gemini_n2b/depot
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OMP_NUM_THREADS=1
export JULIA_NUM_THREADS=64

JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia

cd /nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/deployments/gemini_n2b

$JULIA --project=. experiments/test_tol_n9.jl
