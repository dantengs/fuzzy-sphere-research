#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodelist=example-node-384-3
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --job-name=ZhouSingletTerms
#SBATCH --output=/nfs/work/researcher/ZhouSingletOPE_20260924/results/rank02-%j.out
#SBATCH --error=/nfs/work/researcher/ZhouSingletOPE_20260924/results/rank02-%j.err
set -euo pipefail
SOURCE=/nfs/work/researcher/Zhou_v0.0.3_so5n10_20260923
ROOT=/nfs/work/researcher/ZhouSingletOPE_20260924
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
export JULIA_DEPOT_PATH="$SOURCE/depot:/nfs/work/researcher/Zhou_v0.0.1/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export JULIA_PKG_PRECOMPILE_AUTO=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
echo "SOURCE_SHA=$(sha256sum "$ROOT/scripts/ZhouGenerator.jl" "$ROOT/scripts/gate_rank02_terms.jl")"
/usr/bin/time -f 'GATE_COST wall_s=%e max_rss_kib=%M user_cpu_s=%U system_cpu_s=%S' \
"$JULIA" --startup-file=no --project="$SOURCE/FuzzifiED.jl" --threads=8 \
  "$ROOT/scripts/gate_rank02_terms.jl" "$ROOT/results/rank02_terms_action.csv"
echo RANK02_GATE_COMPLETE
