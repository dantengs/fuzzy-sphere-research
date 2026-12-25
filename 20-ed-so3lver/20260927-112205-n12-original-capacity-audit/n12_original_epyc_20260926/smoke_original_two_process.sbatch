#!/bin/bash
# Test independent original-package segment build then pair load on small N.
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
#SBATCH --job-name=ZhouOriginal2ProcSmoke
#SBATCH --output=epyc-original-smoke-%A_%a.out
#SBATCH --error=epyc-original-smoke-%A_%a.err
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
export N12_PACKAGE_MODE=original
export N12_EXPECT_PACKAGE_SHA=5f3bfdd93049aa8a07719cef9e4057662182a6053c6b71692ff0e9903bc44d7b
export N12_DENSE_GUARD_GIB=320
SEGOUT=$ROOT/smoke/N$N/segments
PAIROUT=$ROOT/smoke/N$N/pair
mkdir -p "$SEGOUT" "$PAIROUT" "$ROOT/depot"
echo "N=$N node=$(hostname) stage=segments original_package=$PACKAGE"
"$JULIA" --startup-file=no --project="$PACKAGE" --threads=4 \
    "$CODE/n12_original_segments.jl" "$N" 0.9753477137817606 segments "$SEGOUT"
export N12_SEGMENT_CHECKPOINT=$SEGOUT/segment_spaces.ckpt
echo "N=$N node=$(hostname) stage=pair independent_process=true"
"$JULIA" --startup-file=no --project="$PACKAGE" --threads=4 \
    "$CODE/n12_original_pair.jl" "$N" 0.9753477137817606 "$PAIROUT"
