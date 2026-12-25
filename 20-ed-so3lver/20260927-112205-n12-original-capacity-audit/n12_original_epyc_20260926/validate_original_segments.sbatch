#!/bin/bash
# Fresh-process, read-only deserialization and structural audit of Job3033.
#SBATCH --partition=normal
#SBATCH --nodelist=example-node-384-4
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --mem=220G
#SBATCH --time=01:00:00
#SBATCH --job-name=ZhouN12OriginalValidate
#SBATCH --output=epyc-original-validate-%j.out
#SBATCH --error=epyc-original-validate-%j.err
set -euo pipefail

ROOT=/nfs/work/researcher/ZhouN12OriginalEPYC_20260926
CODE=$ROOT/code
PACKAGE=/nfs/work/researcher/Zhou_v0.0.3_so5n11_epyc64_gstar_20260924/FuzzifiED.jl
SEGMENT=$ROOT/checkpoints/n12_segments/segment_spaces.ckpt
OUT=$ROOT/validation
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
cd "$CODE"
sha256sum -c deployment.sha256
mkdir -p "$OUT" "$ROOT/depot"
export JULIA_DEPOT_PATH=$ROOT/depot:/nfs/work/researcher/Zhou_v0.0.1/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot
export JULIA_PKG_PRECOMPILE_AUTO=0
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
echo "UTC_START=$(date -u +%FT%TZ) node=$(hostname) job=${SLURM_JOB_ID:-local} read_only_segment=$SEGMENT"
python3 "$CODE/monitor_fast.py" 190 "$OUT/process-memory.tsv" -- \
    "$JULIA" --startup-file=no --project="$PACKAGE" --threads=8 \
    "$CODE/validate_original_segment_checkpoint.jl" "$SEGMENT" "$OUT/validated.tsv"
echo "UTC_END=$(date -u +%FT%TZ)"
