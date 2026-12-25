#!/usr/bin/env bash
set -euo pipefail

# Reuse the audited v1 worker functions and plans, but publish into an
# immutable v2 result root after fixing the compute-node Julia depot.
source /nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/project/dqcp_analysis/clusterseu_20260905_dqcp_full_kk_common_v1.sh

result_base=${DQCP_FULL_KK_RESULT_BASE:-"$job_root/results/clusterseu_prod_20260905_dqcp_full_spectrum_kk_v2"}
deployment_manifest=${DQCP_FULL_KK_DEPLOYMENT_MANIFEST:-"$analysis_dir/dqcp_full_spectrum_kk_deployment_manifest_20260905_v2.sha256"}

export JULIA_DEPOT_PATH=/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot
export JULIA_PKG_PRECOMPILE_AUTO=0

verify_runtime_v2() {
  "$julia_bin" --compiled-modules=no --startup-file=no --threads=1 --project="$project_dir" \
    -e 'using FuzzifiED; @assert VERSION == v"1.10.12"; @assert Base.pkgversion(FuzzifiED) == v"1.3.0"; println("runtime=PASS")'
}
