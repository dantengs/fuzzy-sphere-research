#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --hint=nomultithread
#SBATCH --mem=64G
#SBATCH --time=00:15:00
#SBATCH --job-name=group-root-audit
set -euo pipefail
ROOT=/nfs/work/researcher/alpha_0.1.0_memory/arpack_solver_20260922/group_n11_n12
N=$1
OUT=$2
SCRIPT="$ROOT/code/research/N11_N12_group_theory_20260922"
export JULIA_DEPOT_PATH=/nfs/work/researcher/alpha_0.1.0_memory/arpack_solver_20260922/depot:/home/researcher/.julia
export OPENBLAS_NUM_THREADS=1
srun --cpu-bind=cores /cluster/releases/current/software/julia/1.11.7/bin/julia --startup-file=no --threads=4 --gcthreads=1 "$SCRIPT/audit_singlet_factors.jl" "$N" "$OUT" "$SCRIPT/expected_root_traces.toml"
