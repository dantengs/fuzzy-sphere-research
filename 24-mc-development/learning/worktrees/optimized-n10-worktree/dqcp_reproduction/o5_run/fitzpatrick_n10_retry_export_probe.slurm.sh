#!/usr/bin/env bash
# One-shot compute-node proof that batch-local exports reach an srun step.
# This probe never creates or reads a numerical cache.
#SBATCH --job-name=o5_n10_retry_export_probe
#SBATCH --partition=7day
#SBATCH --nodelist=xeon8488c-1536-0
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --no-requeue

set -euo pipefail

shared=/scratch/researcher/fuzzy_sphere_o5_paper_scale_20260829
project="$shared/versions/fitz_f7e1013/dqcp_reproduction"
julia=/opt/hpc/software/julia/1.11.7/bin/julia

[[ "$(realpath -e -- "$julia")" == "$julia" && -x "$julia" && -f "$julia" && ! -L "$julia" ]]
[[ -f "$project/Project.toml" && -f "$project/Manifest.toml" ]]

export JULIA_DEPOT_PATH="$shared/depot"
export JULIA_NUM_THREADS=1
export JULIA_PKG_PRECOMPILE_AUTO=0
export N10_PROBE_SENTINEL=export-all

srun --export=ALL --ntasks=1 --cpus-per-task=1 \
  "$julia" --compiled-modules=no --startup-file=no --threads=1 \
  --project="$project" -e '
    using FuzzifiED
    @assert VERSION == v"1.11.7"
    @assert Base.pkgversion(FuzzifiED) == v"1.3.0"
    @assert ENV["N10_PROBE_SENTINEL"] == "export-all"
    @assert ENV["JULIA_DEPOT_PATH"] == "/scratch/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
    println("N10 step environment probe passed")
  '
