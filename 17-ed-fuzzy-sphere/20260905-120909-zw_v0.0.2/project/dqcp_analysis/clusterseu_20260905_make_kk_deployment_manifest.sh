#!/usr/bin/env bash
# Create (never overwrite) the source-pin manifest after deployment and after
# an exact eight-row weight11 cache config has been chosen.  This does not
# submit jobs or touch scientific result roots.

set -euo pipefail
[[ $# -eq 2 ]] || {
  echo "usage: $0 CACHE_CONFIG OUTPUT_MANIFEST" >&2
  exit 2
}
job_root=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830
project_dir="$job_root/project"
cache_config="$1"
output="$2"
[[ -f "$cache_config" && ! -L "$cache_config" ]] || { echo "invalid cache config" >&2; exit 2; }
[[ "$cache_config" == "$project_dir/"* ]] || { echo "cache config must be below project" >&2; exit 2; }
[[ "$output" == "$project_dir/docs/"* ]] || { echo "manifest must be below project/docs" >&2; exit 2; }
[[ ! -e "$output" && ! -L "$output" ]] || { echo "refuse existing manifest: $output" >&2; exit 2; }
[[ "$(grep -c $'^1\tso5_dqcp_sp4_half_filled\t10\tweight11\t' "$cache_config")" -eq 8 ]]
! grep -Eq 'REPLACE|\.\.\.' "$cache_config" || { echo "cache config contains placeholders" >&2; exit 2; }

cache_relative="${cache_config#"$project_dir/"}"
files=(
  Project.toml
  Manifest.toml
  docs/clusterseu_20260905_kk_batch_review.json
  dqcp_k_projection/dqcp_k_projection.jl
  dqcp_k_projection/dqcp_projected_ope.jl
  dqcp_analysis/dqcp_kk_cache_contract_20260905.jl
  dqcp_analysis/dqcp_zero_state_cache_20260905.jl
  dqcp_analysis/dqcp_n9_projected_ope_wrapper_20260905.jl
  dqcp_analysis/dqcp_cached_projected_ope_20260905.jl
  dqcp_analysis/dqcp_kk_validate_20260905.jl
  dqcp_analysis/clusterseu_20260905_kk_common.sh
  dqcp_analysis/clusterseu_20260905_kk_wave1_n9.slurm.sh
  dqcp_analysis/clusterseu_20260905_kk_zero.slurm.sh
  dqcp_analysis/clusterseu_20260905_kk_wave3_n10.slurm.sh
  dqcp_analysis/clusterseu_20260905_make_kk_deployment_manifest.sh
  dqcp_analysis/clusterseu_20260905_submit_kk_batch.sh
  "$cache_relative"
)
for file in "${files[@]}"; do
  [[ -f "$project_dir/$file" && ! -L "$project_dir/$file" ]] || {
    echo "missing/symlink deployment file: $file" >&2
    exit 2
  }
done
[[ "$(sha256sum -- "$project_dir/Project.toml" | awk '{print $1}')" == 906491b9a4c59e98a52164d177d81881e83320708455fa296b5aaa621e6d3514 ]]
[[ "$(sha256sum -- "$project_dir/Manifest.toml" | awk '{print $1}')" == 228112484b05f8c6b640bcd55a760b326263a76f82f3c331d4fae4af5e79a92d ]]
set -o noclobber
(
  cd -- "$project_dir"
  sha256sum -- "${files[@]}"
) > "$output"
manifest_sha="$(sha256sum -- "$output" | awk '{print $1}')"
printf 'DEPLOYMENT_MANIFEST=%s\nDEPLOYMENT_MANIFEST_SHA256=%s\n' "$output" "$manifest_sha"
