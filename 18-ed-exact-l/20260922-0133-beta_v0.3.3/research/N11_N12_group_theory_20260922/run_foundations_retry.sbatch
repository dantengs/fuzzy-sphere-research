#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --hint=nomultithread
#SBATCH --mem=128G
#SBATCH --time=00:45:00
#SBATCH --job-name=group-foundations
set -euo pipefail
ROOT=/nfs/work/researcher/alpha_0.1.0_memory/arpack_solver_20260922/group_n11_n12
N=$1
OUT="$ROOT/N${N}_retry1"
mkdir -p "$OUT"
export JULIA_DEPOT_PATH=/nfs/work/researcher/alpha_0.1.0_memory/arpack_solver_20260922/depot:/home/researcher/.julia
export OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 GROUP_BLAS_THREADS=4
scontrol show job "$SLURM_JOB_ID" > "$OUT/job.txt"
srun --cpu-bind=cores /cluster/releases/current/software/julia/1.11.7/bin/julia --startup-file=no --compiled-modules=no --threads=32 --gcthreads=1 "$ROOT/code/research/N11_N12_group_theory_20260922/run_foundations_v2.jl" "$N" "$OUT"
