#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodelist=example-node-384-3
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --mem=128G
#SBATCH --time=02:00:00
#SBATCH --job-name=ZhouSingletN10
#SBATCH --output=/nfs/work/researcher/ZhouSingletOPE_20260924/results/n10-%j.out
#SBATCH --error=/nfs/work/researcher/ZhouSingletOPE_20260924/results/n10-%j.err
set -euo pipefail
SOURCE=/nfs/work/researcher/Zhou_v0.0.3_so5n10_20260923
HALF=/nfs/work/researcher/ZhouOPE_v003_20260924/checkpoints/n10_half_weight11
ATLAS=/nfs/work/researcher/ZhouOPE_v003_20260924/results/n10_atlas_obs/n10_density_atlas_summary.json
ROOT=/nfs/work/researcher/ZhouSingletOPE_20260924
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
export JULIA_DEPOT_PATH="$SOURCE/depot:/nfs/work/researcher/Zhou_v0.0.1/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export JULIA_PKG_PRECOMPILE_AUTO=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
exec 9>"$ROOT/n10.lock"
flock -n 9 || { echo N10_SINGLET_BUSY; exit 1; }
echo "SOURCE_SHA=$(sha256sum "$ROOT/scripts/run_n10_singlet_response.jl" "$ROOT/scripts/ZhouGenerator.jl")"
/usr/bin/time -f 'N10_SINGLET_COST wall_s=%e max_rss_kib=%M user_cpu_s=%U system_cpu_s=%S' \
"$JULIA" --startup-file=no --project="$SOURCE/FuzzifiED.jl" --threads=32 \
  "$ROOT/scripts/run_n10_singlet_response.jl" \
  "$SOURCE/checkpoints/n10_g0p9437_k32" "$HALF" "$ATLAS" \
  "$ROOT/results/n10_minimal_v2" 32
echo N10_SINGLET_MINIMAL_COMPLETE
