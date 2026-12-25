#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodelist=example-node-384-3
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --mem=128G
#SBATCH --time=02:00:00
#SBATCH --job-name=ExactLN18Ctl
#SBATCH --output=/nfs/work/researcher/Zhou_v0.0.1/results/exactl-%j.out
#SBATCH --error=/nfs/work/researcher/Zhou_v0.0.1/results/exactl-%j.err
set -euo pipefail
ROOT=/nfs/work/researcher/alpha_0.1.0_memory/arpack_solver_20260922
BENCH=/nfs/work/researcher/exact_l_paper_benchmark_20260922
CONTROL=/nfs/work/researcher/Zhou_v0.0.1/exactl_control
export JULIA_DEPOT_PATH="$ROOT/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export JULIA_LOAD_PATH="$ROOT/vendor:$BENCH/FuzzySphereLDiag/src:$CONTROL/src:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/versions/dqcp_reproduction_2f2dc4f:@:@stdlib"
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
cd "$CONTROL"
/usr/bin/time -v -o "/nfs/work/researcher/Zhou_v0.0.1/results/exactl-rss-${SLURM_JOB_ID}.txt" \
  /cluster/releases/current/software/julia/1.11.7/bin/julia \
  --startup-file=no --compiled-modules=no --threads=64 \
  "$CONTROL/scripts/benchmark_n18_64cores.jl"
