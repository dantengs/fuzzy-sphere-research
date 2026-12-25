#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodelist=example-node-384-2
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --mem=192G
#SBATCH --time=04:00:00
#SBATCH --job-name=ZhouN11SingletSTT
#SBATCH --output=/nfs/work/researcher/ZhouSingletOPE_N11_20260924/results/n11-tensor-%j.out
#SBATCH --error=/nfs/work/researcher/ZhouSingletOPE_N11_20260924/results/n11-tensor-%j.err
set -euo pipefail
: "${HALF_SEG_SHA:?set validated N11 half segment payload SHA}"
: "${HALF_L0_SHA:?set validated N11 half L0 eig payload SHA}"
: "${TF_ENERGY:?set validated N11 T_F energy}"
SOURCE=/nfs/work/researcher/Zhou_v0.0.3_so5n11_epyc64_gstar_20260924
HALF=/nfs/work/researcher/ZhouOPE_N11_phi_20260924/checkpoints/n11_half_weight11
ROOT=/nfs/work/researcher/ZhouSingletOPE_N11_20260924
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
export JULIA_DEPOT_PATH="$SOURCE/depot:/nfs/work/researcher/Zhou_v0.0.1/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"
export JULIA_PKG_PRECOMPILE_AUTO=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
exec 9>"$ROOT/n11_tensor.lock"
flock -n 9 || { echo N11_TENSOR_BUSY; exit 1; }
echo "SOURCE_SHA=$(sha256sum "$ROOT/scripts/run_n11_singlet_tensor.jl" "$ROOT/scripts/ZhouGenerator.jl")"
/usr/bin/time -f 'N11_TENSOR_COST wall_s=%e max_rss_kib=%M user_cpu_s=%U system_cpu_s=%S' \
"$JULIA" --startup-file=no --project="$SOURCE/FuzzifiED.jl" --threads=32 \
  "$ROOT/scripts/run_n11_singlet_tensor.jl" \
  "$SOURCE/checkpoints/n11_gstar_k40" "$HALF" "$ROOT/results/n11_core" \
  "$ROOT/results/n11_tensor_v2" "$HALF_SEG_SHA" "$HALF_L0_SHA" "$TF_ENERGY" \
  "/nfs/work/researcher/ZhouOPE_N11_phi_20260924/results/n11_half_parity_L0.csv"
echo N11_SINGLET_TENSOR_COMPLETE
