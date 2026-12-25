#!/bin/bash
# N4/N6 same-package pair smoke under the fast monitor used by the EPYC pair.
#SBATCH --partition=normal
#SBATCH --exclude=example-node-384-4,xeon8488c-1536-0
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --mem=24G
#SBATCH --time=01:00:00
#SBATCH --array=4,6
#SBATCH --job-name=ZhouOriginalFastSmoke
#SBATCH --output=epyc-fast-smoke-%A_%a.out
#SBATCH --error=epyc-fast-smoke-%A_%a.err
set -euo pipefail

ROOT=/nfs/work/researcher/ZhouN12OriginalEPYC_20260926
CODE=$ROOT/code
PACKAGE=/nfs/work/researcher/Zhou_v0.0.3_so5n11_epyc64_gstar_20260924/FuzzifiED.jl
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
N=$SLURM_ARRAY_TASK_ID
test "$N" = 4 || test "$N" = 6
cd "$CODE"
sha256sum -c deployment.sha256
export JULIA_DEPOT_PATH=$ROOT/depot:/nfs/work/researcher/Zhou_v0.0.1/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot
export JULIA_PKG_PRECOMPILE_AUTO=0
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export N12_DENSE_GUARD_GIB=320
export N12_SEGMENT_CHECKPOINT=$ROOT/smoke/N$N/segments/segment_spaces.ckpt
OUT=$ROOT/smoke_fast/N$N/pair
mkdir -p "$OUT"
echo "N=$N node=$(hostname) same_package_checkpoint=$N12_SEGMENT_CHECKPOINT monitor_interval_s=0.25"
python3 "$CODE/monitor_fast.py" 8 "$OUT/process-memory.tsv" -- \
    "$JULIA" --startup-file=no --project="$PACKAGE" --threads=4 \
    "$CODE/n12_original_pair.jl" "$N" 0.9753477137817606 "$OUT"
