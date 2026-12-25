#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=96G
#SBATCH --hint=nomultithread
#SBATCH --time=00:20:00
#SBATCH --job-name=SO5-sparsity-test
set -euo pipefail
ROOT=/nfs/work/researcher/alpha_0.1.0_memory/arpack_solver_20260922
export OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4
srun --cpu-bind=cores /cluster/releases/current/software/julia/1.11.7/bin/julia --startup-file=no --threads=1 "$ROOT/sparsity_probe_v1/probe.jl" "$ROOT" "$ROOT/results/sparsity_probe_v1"
