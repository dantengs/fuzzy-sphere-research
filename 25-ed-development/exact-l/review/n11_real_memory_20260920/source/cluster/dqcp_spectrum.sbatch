#!/usr/bin/env bash
# N11 single-job validation followed by the requested 256-core calculation.
set -euo pipefail
project_root=$1
task_toml=$2
output_dir=$3
julia_bin=$4
depot=$5
mkdir -p "$output_dir"
cd "$project_root"
export JULIA_DEPOT_PATH="$depot"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 BLAS_NUM_THREADS=1
printf 'phase=targeted_tests job=%s node=%s\n' "$SLURM_JOB_ID" "$SLURMD_NODENAME"
srun --exact --nodes=1 --ntasks=1 --cpus-per-task=2 --hint=nomultithread --cpu-bind=cores \
    "$julia_bin" --startup-file=no --project="$project_root" --threads=2 \
    "$project_root/test/n11_preflight.jl"
printf 'phase=n11_spectrum threads=%s\n' "$SLURM_CPUS_PER_TASK"
srun --exact --nodes=1 --ntasks=1 --cpus-per-task="$SLURM_CPUS_PER_TASK" --hint=nomultithread --cpu-bind=cores \
    "$julia_bin" --startup-file=no --project="$project_root" --threads="$SLURM_CPUS_PER_TASK" \
    "$project_root/experiments/dqcp_cft_spectrum.jl" "$task_toml" "$output_dir"
