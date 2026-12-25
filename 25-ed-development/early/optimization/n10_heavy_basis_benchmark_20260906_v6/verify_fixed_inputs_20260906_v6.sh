#!/usr/bin/env bash
set -euo pipefail
umask 077

output=${1:-}
[[ -n "$output" && ! -e "$output" ]] || exit 2
project=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/project
plan_root=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/results/clusterseu_prod_20260905_dqcp_full_spectrum_cache_v5/plans_v6/nm10
generator="$project/dqcp_analysis/generator_n10_compat_20260905_v8"
depot=/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot
julia=/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/runtime/julia-1.10.12/bin/julia
deployment="$project/dqcp_analysis/dqcp_full_spectrum_kk_deployment_manifest_20260905_v8.sha256"

check_file() {
  local name=$1 expected=$2 path=$3
  [[ -f "$path" && ! -L "$path" && "$(realpath -e -- "$path")" == "$path" ]] || exit 2
  local actual
  actual=$(sha256sum -- "$path" | awk '{print $1}')
  [[ "$actual" == "$expected" ]] || { echo "$name hash mismatch" >&2; exit 2; }
  printf '%s\t%s\t%s\n' "$name" "$actual" "$path"
}

temporary="${output}.tmp.$$"
[[ ! -e "$temporary" ]] || exit 2
trap 'rm -f -- "$temporary"' EXIT
{
  printf 'schema\tdqcp-n10-heavy-basis-benchmark/20260906-v6\n'
  check_file project 906491b9a4c59e98a52164d177d81881e83320708455fa296b5aaa621e6d3514 "$project/Project.toml"
  check_file manifest 228112484b05f8c6b640bcd55a760b326263a76f82f3c331d4fae4af5e79a92d "$project/Manifest.toml"
  check_file deployment_manifest 269c9ebf35df86b9970c83cc4233a15e589fd94a087143457c07e37672576288 "$deployment"
  check_file production_worker 6a247b7b531c86f7c552c3602165e135b7f64cce14933b8d3337c22c38ad13fe "$project/dqcp_analysis/dqcp_full_spectrum_kk_shard_20260905_v1.jl"
  check_file production_contract 74d7e50dafaa66643b65ac06c36b51f0d4c7f9859ccdb6271bc7238da05b1c24 "$project/dqcp_analysis/dqcp_full_spectrum_kk_contract_20260905_v1.jl"
  check_file shard_plan 0f885f70accbee4c491c1b162e840dccceb8c6bbcccc9242df146713f913318c "$plan_root/shard_plan.csv"
  check_file membership 5d718c464d5856ab32b365a38c24c13f1a1ea4cf9dcdbe537c9ee6f5a789bae4 "$plan_root/physical_multiplet_membership.csv"
  check_file generator_summary d8f808430bcb396d14c9293b436530652d9daede3f13190d84bb2ea6bff32238 "$generator/summary.csv"
  check_file generator_coefficients 273db3dc441802508a72ca9b34321c9dfb62e0b45e009271ef3debab3dc772a6 "$generator/generator_coefficients.csv"
  check_file fuzzified_opmat d6588444da12bc6af10c8e39e64ad98a8772e30584f5a7fda08c14b0e21b3076 "$depot/packages/FuzzifiED/TI4R3/src/core/opmat.jl"
  (
    cd -- "$project"
    sha256sum --strict --check "$deployment" >/dev/null
  )
  env -i PATH=/usr/bin:/bin HOME=/nonexistent JULIA_DEPOT_PATH="$depot" JULIA_PKG_PRECOMPILE_AUTO=0 JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 \
    "$julia" --threads=1 --startup-file=no --compiled-modules=no --project="$project" -e '
      using FuzzifiED, LinearAlgebra, TOML
      VERSION == v"1.10.12" || error("Julia version")
      Base.pkgversion(FuzzifiED) == v"1.3.0" || error("FuzzifiED version")
      Threads.nthreads() == 1 && BLAS.get_num_threads() == 1 || error("thread identity")
      manifest = TOML.parsefile(joinpath(dirname(Base.active_project()), "Manifest.toml"))
      f = only(manifest["deps"]["FuzzifiED"])
      j = only(manifest["deps"]["FuzzifiED_jll"])
      VersionNumber(j["version"]) == v"1.2.4+0" || error("FuzzifiED_jll version")
      f["git-tree-sha1"] == "1098d72c41271978ecb1053b137cf374f8b21824" || error("FuzzifiED tree")
      j["git-tree-sha1"] == "ca34b4516676853c8bd82e91f23b04819561701c" || error("FuzzifiED_jll tree")
      println("julia_version\t", VERSION)
      println("fuzzified_version\t", Base.pkgversion(FuzzifiED))
      println("fuzzified_tree\t", f["git-tree-sha1"])
      println("fuzzified_jll_version\t", j["version"])
      println("fuzzified_jll_tree\t", j["git-tree-sha1"])
      println("julia_threads\t", Threads.nthreads())
      println("blas_threads\t", BLAS.get_num_threads())
    '
} > "$temporary"
mv -- "$temporary" "$output"
trap - EXIT
