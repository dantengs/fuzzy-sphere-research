#!/usr/bin/env bash
#SBATCH --job-name=dqcp_kk_n10_cached
#SBATCH --partition=normal
#SBATCH --constraint=amd
#SBATCH --exclude=example-node-384-4
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=256
#SBATCH --threads-per-core=1
#SBATCH --exclusive
#SBATCH --mem=320G
#SBATCH --time=24:00:00
#SBATCH --no-requeue
#SBATCH --chdir=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/project
#SBATCH --output=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/logs/dqcp_kk_n10_cached_%j.out
#SBATCH --error=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/logs/dqcp_kk_n10_cached_%j.err

set -euo pipefail
job_root=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830
project_dir="$job_root/project"
: "${DEPLOYMENT_MANIFEST:?Set DEPLOYMENT_MANIFEST}" \
  "${DEPLOYMENT_MANIFEST_SHA256:?Set DEPLOYMENT_MANIFEST_SHA256}" \
  "${CACHE_CONFIG:?Set CACHE_CONFIG}" \
  "${ZERO1_ROOT:?Set ZERO1_ROOT}" "${ZERO2_ROOT:?Set ZERO2_ROOT}" \
  "${ZERO13_ROOT:?Set ZERO13_ROOT}"
[[ "$DEPLOYMENT_MANIFEST_SHA256" =~ ^[0-9a-f]{64}$ ]]
[[ -f "$DEPLOYMENT_MANIFEST" && ! -L "$DEPLOYMENT_MANIFEST" ]]
[[ "$(sha256sum -- "$DEPLOYMENT_MANIFEST" | awk '{print $1}')" == "$DEPLOYMENT_MANIFEST_SHA256" ]]
(cd -- "$project_dir" && sha256sum --strict -c "$DEPLOYMENT_MANIFEST")
source "$project_dir/dqcp_analysis/clusterseu_20260905_kk_common.sh"

NM=10
worker="$project_dir/dqcp_analysis/dqcp_cached_projected_ope_20260905.jl"
kk_production_main n10_cached "$worker" \
  "$julia_bin" --threads=1 --startup-file=no --compiled-modules=no --project="$project_dir" \
  "$worker" --nm=10 --u0=1.0 --v0=-0.9437 --cache-config="$CACHE_CONFIG" \
  --zero1-root="$ZERO1_ROOT" --zero2-root="$ZERO2_ROOT" --zero13-root="$ZERO13_ROOT" \
  --num-th=48 --k2-threshold=0.25 --include-gradient=false \
  --max-fit-condition=1e5 --outdir="$RUN_ROOT"
