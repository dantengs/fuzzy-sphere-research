#!/bin/bash
# Small original-package execution gate; may run while Job 3021 owns Xeon.
#SBATCH --partition=normal
#SBATCH --exclude=example-node-1536-0
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --mem=24G
#SBATCH --time=01:00:00
#SBATCH --array=4,6
#SBATCH --job-name=ZhouOriginalSmoke
#SBATCH --output=n12-original-smoke-%A_%a.out
#SBATCH --error=n12-original-smoke-%A_%a.err
set -euo pipefail

ROOT=/nfs/work/researcher/ZhouN12OriginalBaseline_20260926
PACKAGE=/nfs/work/researcher/Zhou_v0.0.3_so5n11_epyc64_gstar_20260924/FuzzifiED.jl
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
N=$SLURM_ARRAY_TASK_ID
OUT=$ROOT/smoke/N$N
test "$N" = 4 || test "$N" = 6
cd "$ROOT/code"
sha256sum -c deployment.sha256
mkdir -p "$OUT" "$ROOT/depot"
export JULIA_DEPOT_PATH=$ROOT/depot:/nfs/work/researcher/Zhou_v0.0.1/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot
export JULIA_PKG_PRECOMPILE_AUTO=0
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
echo "N=$N node=$(hostname) package=$PACKAGE package_mode=original g=0.9753477137817606"
COMMAND=("$JULIA" --startup-file=no --project="$PACKAGE" --threads=4
    "$ROOT/code/n12_original_baseline.jl" "$N" 0.9753477137817606 "$OUT")
if [[ -x /usr/bin/time ]]; then
    /usr/bin/time -v -o "$OUT/time-${SLURM_JOB_ID}.txt" "${COMMAND[@]}"
else
    "${COMMAND[@]}"
fi
