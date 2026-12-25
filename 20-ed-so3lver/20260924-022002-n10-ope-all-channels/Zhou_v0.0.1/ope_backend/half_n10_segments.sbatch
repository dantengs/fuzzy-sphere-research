#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodelist=example-node-384-3
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --mem=128G
#SBATCH --time=04:00:00
#SBATCH --job-name=ZhouHalfN10Seg
#SBATCH --output=/nfs/work/researcher/ZhouOPE_v003_20260924/results/half-n10-seg-%j.out
#SBATCH --error=/nfs/work/researcher/ZhouOPE_v003_20260924/results/half-n10-seg-%j.err
set -euo pipefail
SOURCE=/nfs/work/researcher/Zhou_v0.0.3_so5n10_20260923
ROOT=/nfs/work/researcher/ZhouOPE_v003_20260924
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
export JULIA_DEPOT_PATH="$SOURCE/depot:/nfs/work/researcher/Zhou_v0.0.1/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export JULIA_PKG_PRECOMPILE_AUTO=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
mkdir -p "$ROOT/checkpoints/n10_half_weight11"
exec 9>"$ROOT/checkpoints/n10_half_weight11/job.lock"
flock -n 9 || { echo HALF_N10_BUSY; exit 1; }
echo "SOURCE_SHA=$(sha256sum "$ROOT/scripts/half_sector_probe.jl" "$ROOT/scripts/half_sector_n10.jl")"
/usr/bin/time -f 'SEGMENT_COST wall_s=%e max_rss_kib=%M user_cpu_s=%U system_cpu_s=%S' \
"$JULIA" --startup-file=no --project="$SOURCE/FuzzifiED.jl" --threads=32 \
  "$ROOT/scripts/half_sector_n10.jl" segments \
  "$ROOT/checkpoints/n10_half_weight11" "$SOURCE" \
  "$ROOT/results/n10_atlas_obs/n10_density_atlas_summary.json" 32
echo HALF_N10_SEGMENT_COMPLETE
