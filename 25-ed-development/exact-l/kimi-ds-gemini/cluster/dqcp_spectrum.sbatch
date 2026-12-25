#!/usr/bin/env bash
# Arguments are passed by submit_cft_spectra.py as separate, quoted argv items:
# PROJECT_ROOT TASK_TOML OUTPUT_DIR JULIA_EXECUTABLE JULIA_DEPOT_PATH
set -euo pipefail

if [[ $# -ne 5 ]]; then
    echo "usage: dqcp_spectrum.sbatch PROJECT_ROOT TASK_TOML OUTPUT_DIR JULIA_EXECUTABLE JULIA_DEPOT_PATH" >&2
    exit 2
fi

project_root=$1
task_toml=$2
output_dir=$3
julia_bin=$4
depot=$5

mkdir -p "$output_dir"
cd "$project_root"
if [[ -n "$depot" ]]; then
    export JULIA_DEPOT_PATH="$depot"
fi
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OMP_NUM_THREADS=1
export BLAS_NUM_THREADS=1

srun --exact --nodes=1 --ntasks=1 \
    --cpus-per-task="${SLURM_CPUS_PER_TASK:?missing Slurm CPU allocation}" \
    --hint=nomultithread --cpu-bind=cores \
    "$julia_bin" --startup-file=no --project="$project_root" \
    --threads="${SLURM_CPUS_PER_TASK:?missing Slurm CPU allocation}" \
    "$project_root/experiments/dqcp_cft_spectrum.jl" "$task_toml" "$output_dir"
