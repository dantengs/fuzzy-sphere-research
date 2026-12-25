#!/bin/bash
# Prepared only. Generates the one shared N12 pair input after review.
#SBATCH --partition=long
#SBATCH --nodelist=xeon8488c-1536-0
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --job-name=ZhouN12SharedPsi
#SBATCH --output=n12-shared-psi-%j.out
#SBATCH --error=n12-shared-psi-%j.err
set -euo pipefail
ROOT=/nfs/work/researcher/ZhouN12Resource_20260926
SCRIPT=$ROOT/scripts/make_n12_shared_psi.jl
OUT=$ROOT/shared/max_pair_psi_f64le.bin
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
: "${N12_VECTOR_SCRIPT_SHA:?approved shared-vector generator SHA required}"
test -x "$JULIA" && test -f "$SCRIPT"
test "$(sha256sum "$SCRIPT" | cut -d' ' -f1)" = "$N12_VECTOR_SCRIPT_SHA"
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
mkdir -p "$ROOT/shared"
exec 9>"$ROOT/shared/.job.lock"
flock -n 9 || { echo 'Another shared-vector job owns this output' >&2; exit 73; }
echo "UTC_START=$(date -u +%FT%TZ) node=$(hostname) job=${SLURM_JOB_ID:-local}"
"$JULIA" --startup-file=no --threads=1 "$SCRIPT" 12 "$OUT"
echo "UTC_END=$(date -u +%FT%TZ) vector_sha256=$(cat "$OUT.sha256")"
