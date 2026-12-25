#!/usr/bin/env bash
set -euo pipefail
umask 077
job_root=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830
project_dir="$job_root/project"
analysis_dir="$project_dir/dqcp_analysis"
plan_base="$job_root/results/dqcp_full_spectrum_kk_plans_20260905_v1"
[[ ! -e "$plan_base" ]] || { echo "refuse existing plan root" >&2; exit 2; }
deployment_manifest="$analysis_dir/dqcp_full_spectrum_kk_deployment_manifest_20260905_v1.sha256"
[[ -f "$deployment_manifest" && ! -L "$deployment_manifest" ]] || { echo "missing deployment manifest" >&2; exit 2; }
(cd "$project_dir" && sha256sum --strict --check "$deployment_manifest")

expect_sha() {
  local expected=$1 path=$2 actual
  [[ -f "$path" && ! -L "$path" ]] || { echo "invalid input: $path" >&2; exit 2; }
  actual=$(sha256sum -- "$path" | awk '{print $1}')
  [[ "$actual" == "$expected" ]] || { echo "input hash mismatch: $path" >&2; exit 2; }
}

inputs="$analysis_dir/full_spectrum_inputs_20260905_v1"
expect_sha ab9363fcaab97b53809c813ca89986f1d1324ed9b18a404b454982924f27c09c "$inputs/n6_spectrum.csv"
expect_sha e94fb109708045ed3e951ac465aba20739431f2fa76051a93c9ca87d57b70916 "$inputs/n6_spectrum_sector_states.csv"
expect_sha 13207ad737855f89b650d27b0daa1248eb459779f3a4e225ed08acefcf176272 "$inputs/n7_spectrum.csv"
expect_sha 35b48aeee033c5fd2fac49bc15f7b63e21069a212d66e89bcdec179ac1b37486 "$inputs/n7_spectrum_sector_states.csv"
expect_sha fab1ed4ff4c4c62335a98749d993ed9adb47f49351b42dda76c5c730c6322e97 "$inputs/n8_spectrum.csv"
expect_sha 2855f26b1a103ab1c78e4ffd0610f94af6c05d532e79da6ecbf8f7f290562838 "$inputs/n8_spectrum_sector_states.csv"
expect_sha b3a6dd6bfd39b3fad34b8a2bac80c5779abef3da268002cd51c14e9033a6f1a8 "$inputs/so5_nm9_spectrum_normalized.csv"
expect_sha d1b8b21135bcf1fa75e1dbc1f3b8d978d10a98a6ffa36d4cf40235a3b5b13b44 "$inputs/so5_nm9_full_spectrum_sector_states.csv"
expect_sha da0e11b45879a4a1ec679c495fc6ee69abbae9fdbd6be7c73eab249bad1ad6de "$inputs/nm10_spectrum_normalized_lossless.csv"
for item in 6:bdcfab0cebd0a6714211b6cfd625c03ed3c36fbe89a26c764118d49a66cc60a1 7:a3232dcd6813a8291a537febec807bfa2fb3aac346eef764c2c12475b22d638f 8:ad7eecd489695c621d9a12e299e9bd0c642290c6659c7a2f78b126551efa4c62; do
  nm=${item%%:*}; digest=${item#*:}; expect_sha "$digest" "$inputs/n${nm}_existing_channel_diagnostics.csv"
done
mkdir -- "$plan_base"
python3 "$analysis_dir/build_dqcp_full_kk_cache_index_20260905_v1.py" \
  --results-root="$job_root/results" --out="$plan_base/nm10_cache_index.csv"
python3 "$analysis_dir/build_dqcp_full_spectrum_kk_plan_20260905_v1.py" --nm=6 --normalized="$inputs/n6_spectrum.csv" --sector-states="$inputs/n6_spectrum_sector_states.csv" --existing-classified="$inputs/n6_existing_channel_diagnostics.csv" --outdir="$plan_base/nm6"
python3 "$analysis_dir/build_dqcp_full_spectrum_kk_plan_20260905_v1.py" --nm=7 --normalized="$inputs/n7_spectrum.csv" --sector-states="$inputs/n7_spectrum_sector_states.csv" --existing-classified="$inputs/n7_existing_channel_diagnostics.csv" --outdir="$plan_base/nm7"
python3 "$analysis_dir/build_dqcp_full_spectrum_kk_plan_20260905_v1.py" --nm=8 --normalized="$inputs/n8_spectrum.csv" --sector-states="$inputs/n8_spectrum_sector_states.csv" --existing-classified="$inputs/n8_existing_channel_diagnostics.csv" --outdir="$plan_base/nm8"
python3 "$analysis_dir/build_dqcp_full_spectrum_kk_plan_20260905_v1.py" --nm=9 --normalized="$inputs/so5_nm9_spectrum_normalized.csv" --sector-states="$inputs/so5_nm9_full_spectrum_sector_states.csv" --outdir="$plan_base/nm9"
python3 "$analysis_dir/build_dqcp_full_spectrum_kk_plan_20260905_v1.py" --nm=10 --normalized="$inputs/nm10_spectrum_normalized_lossless.csv" --sector-states="$inputs/nm10_spectrum_normalized_lossless.csv" --cache-index="$plan_base/nm10_cache_index.csv" --outdir="$plan_base/nm10"
for nm in 6 7 8 9 10; do python3 "$analysis_dir/validate_dqcp_full_spectrum_kk_20260905_v1.py" --plan-dir="$plan_base/nm$nm"; done
echo status=PASS
