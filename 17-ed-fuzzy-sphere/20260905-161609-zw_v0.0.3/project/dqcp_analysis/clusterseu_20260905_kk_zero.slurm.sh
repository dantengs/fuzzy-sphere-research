#!/usr/bin/env bash
#SBATCH --job-name=dqcp_kk_n10_zero
#SBATCH --partition=normal
#SBATCH --constraint=amd
#SBATCH --exclude=example-node-384-4
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=256
#SBATCH --threads-per-core=1
#SBATCH --exclusive
#SBATCH --mem=260G
#SBATCH --time=12:00:00
#SBATCH --no-requeue
#SBATCH --chdir=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/project
#SBATCH --output=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/logs/dqcp_kk_n10_zero_%j.out
#SBATCH --error=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/logs/dqcp_kk_n10_zero_%j.err

set -euo pipefail
job_root=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830
project_dir="$job_root/project"
: "${DEPLOYMENT_MANIFEST:?Set DEPLOYMENT_MANIFEST}" \
  "${DEPLOYMENT_MANIFEST_SHA256:?Set DEPLOYMENT_MANIFEST_SHA256}" \
  "${SECTOR:?Set SECTOR to 1, 2, or 13}"
[[ "$SECTOR" == 1 || "$SECTOR" == 2 || "$SECTOR" == 13 ]]
[[ "$DEPLOYMENT_MANIFEST_SHA256" =~ ^[0-9a-f]{64}$ ]]
[[ -f "$DEPLOYMENT_MANIFEST" && ! -L "$DEPLOYMENT_MANIFEST" ]]
[[ "$(sha256sum -- "$DEPLOYMENT_MANIFEST" | awk '{print $1}')" == "$DEPLOYMENT_MANIFEST_SHA256" ]]
(cd -- "$project_dir" && sha256sum --strict -c "$DEPLOYMENT_MANIFEST")
source "$project_dir/dqcp_analysis/clusterseu_20260905_kk_common.sh"

NM=10
worker="$project_dir/dqcp_analysis/dqcp_zero_state_cache_20260905.jl"
kk_production_main zero "$worker" \
  "$julia_bin" --threads=1 --startup-file=no --compiled-modules=no --project="$project_dir" \
  "$worker" --nm=10 --u0=1.0 --v0=-0.9437 --states=50 --sector-index="$SECTOR" \
  --num-th=48 --eig-tol=1e-8 --ncv=110 --test-mode=false --outdir="$RUN_ROOT"

