#!/usr/bin/env bash
# Create (without overwriting) the exact source allowlist for recovery v3.
set -euo pipefail
[[ $# -eq 2 ]] || { echo "usage: $0 CACHE_CONFIG OUTPUT_MANIFEST" >&2; exit 2; }
job_root=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830
project_dir="$job_root/project"
cache_config="$1"
output="$2"
expected_config="$project_dir/dqcp_analysis/clusterseu_20260905_kk_cache_sources.template.tsv"
expected_output="$project_dir/docs/clusterseu_20260905_kk_wave3_recovery_v3_deployment.sha256"
[[ "$cache_config" == "$expected_config" && "$output" == "$expected_output" ]]
[[ -f "$cache_config" && ! -L "$cache_config" && ! -e "$output" && ! -L "$output" ]]
[[ "$(grep -c $'^1\tso5_dqcp_sp4_half_filled\t10\tweight11\t' "$cache_config")" -eq 8 ]]
! grep -Eq 'REPLACE|\.\.\.' "$cache_config"
files=(
  Project.toml Manifest.toml
  dqcp_k_projection/dqcp_k_projection.jl dqcp_k_projection/dqcp_projected_ope.jl
  dqcp_analysis/dqcp_kk_cache_contract_20260905.jl
  dqcp_analysis/dqcp_cached_projected_ope_20260905.jl
  dqcp_analysis/dqcp_kk_validate_20260905.jl
  dqcp_analysis/clusterseu_20260905_kk_common.sh
  dqcp_analysis/dqcp_kk_recovery_contract_20260905_v2.jl
  dqcp_analysis/dqcp_cached_projected_ope_20260905_v2.jl
  dqcp_analysis/dqcp_kk_validate_20260905_v2.jl
  dqcp_analysis/clusterseu_20260905_kk_common_v2.sh
  dqcp_analysis/dqcp_kk_energy_order_contract_20260905_v3.jl
  dqcp_analysis/dqcp_cached_projected_ope_20260905_v3.jl
  dqcp_analysis/dqcp_kk_validate_20260905_v3.jl
  dqcp_analysis/clusterseu_20260905_kk_common_v3.sh
  dqcp_analysis/clusterseu_20260905_kk_wave3_n10_v3.slurm.sh
  dqcp_analysis/clusterseu_20260905_make_kk_recovery_manifest_v3.sh
  dqcp_analysis/clusterseu_20260905_submit_kk_recovery_v3.sh
  dqcp_analysis/clusterseu_20260905_kk_cache_sources.template.tsv
)
for file in "${files[@]}"; do
  [[ -f "$project_dir/$file" && ! -L "$project_dir/$file" ]] || { echo "missing/symlink v3 source: $file" >&2; exit 2; }
done
[[ "$(printf '%s\n' "${files[@]}" | LC_ALL=C sort -u | wc -l)" -eq "${#files[@]}" ]]
[[ "$(sha256sum -- "$project_dir/Project.toml" | awk '{print $1}')" == 906491b9a4c59e98a52164d177d81881e83320708455fa296b5aaa621e6d3514 ]]
[[ "$(sha256sum -- "$project_dir/Manifest.toml" | awk '{print $1}')" == 228112484b05f8c6b640bcd55a760b326263a76f82f3c331d4fae4af5e79a92d ]]
set -o noclobber
(cd -- "$project_dir" && sha256sum -- "${files[@]}") > "$output"
printf 'DEPLOYMENT_MANIFEST=%s\nDEPLOYMENT_MANIFEST_SHA256=%s\n' "$output" "$(sha256sum -- "$output" | awk '{print $1}')"
