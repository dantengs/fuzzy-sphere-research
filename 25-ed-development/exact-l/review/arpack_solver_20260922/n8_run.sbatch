#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --hint=nomultithread
#SBATCH --constraint=epyc9755
#SBATCH --time=00:15:00
#SBATCH --job-name=ARPACK-N8
set -euo pipefail
ROOT=/nfs/work/researcher/alpha_0.1.0_memory/arpack_solver_20260922
export JULIA_DEPOT_PATH="$ROOT/depot:/nfs/work/researcher/alpha_0.1.0_memory/exactl_so5_n8_20260921_212503/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export JULIA_LOAD_PATH="$ROOT/vendor:@:@stdlib"
export OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4
mkdir -p "$ROOT/n8_results_verified"
hostname > "$ROOT/n8_results_verified/node.txt"
srun --cpu-bind=cores /usr/bin/time -v -o "$ROOT/n8_results_verified/process_resources.txt" /cluster/releases/current/software/julia/1.11.7/bin/julia --project="$ROOT/env" --startup-file=no --compiled-modules=no --threads=1 "$ROOT/n8_compare.jl" "$ROOT/code" /nfs/work/researcher/alpha_0.1.0_memory/exactl_so5_irreps_n8_20260921_2142/results "$ROOT/n8_results_verified"
for target in singlet vector tensor; do
  srun --cpu-bind=cores /cluster/releases/current/software/julia/1.11.7/bin/julia --project="$ROOT/env" --startup-file=no --compiled-modules=no --threads=1 "$ROOT/code/research/so5_exactl_reduction_20260921/solve_saved_irrep.jl" "/nfs/work/researcher/alpha_0.1.0_memory/exactl_so5_irreps_n8_20260921_2142/results/$target/reduced.jls" "$ROOT/n8_entrypoints/$target" "/nfs/work/researcher/alpha_0.1.0_memory/exactl_so5_irreps_n8_20260921_2142/results/$target/report.toml"
done