#!/usr/bin/env bash
# Five-job submitter for clusterseu_20260905_dqcp_kk_n9_n10_v1.
# No default action: --mode=submit additionally requires the exact approval ACK.

set -euo pipefail
mode=''
batch_id='clusterseu_20260905_dqcp_kk_n9_n10_v1'
deployment_manifest=''
deployment_sha=''
cache_config=''
approval_ack=''
for arg in "$@"; do
  case "$arg" in
    --mode=plan|--mode=test-only|--mode=submit) mode="${arg#*=}" ;;
    --deployment-manifest=*) deployment_manifest="${arg#*=}" ;;
    --deployment-sha256=*) deployment_sha="${arg#*=}" ;;
    --cache-config=*) cache_config="${arg#*=}" ;;
    --approval-ack=*) approval_ack="${arg#*=}" ;;
    *) echo "unknown argument: $arg" >&2; exit 2 ;;
  esac
done
[[ -n "$mode" ]] || {
  echo "usage: $0 --mode=plan|test-only|submit --deployment-manifest=PATH --deployment-sha256=HEX --cache-config=PATH [--approval-ack=$batch_id]" >&2
  exit 2
}

job_root=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830
project_dir="$job_root/project"
scripts="$project_dir/dqcp_analysis"
excluded=example-node-384-4
[[ "$deployment_sha" =~ ^[0-9a-f]{64}$ ]] || { echo "invalid deployment hash" >&2; exit 2; }
[[ -f "$deployment_manifest" && ! -L "$deployment_manifest" ]] || { echo "invalid deployment manifest" >&2; exit 2; }
[[ "$(sha256sum -- "$deployment_manifest" | awk '{print $1}')" == "$deployment_sha" ]] || { echo "deployment anchor mismatch" >&2; exit 2; }
(cd -- "$project_dir" && sha256sum --strict -c "$deployment_manifest")
[[ -f "$cache_config" && ! -L "$cache_config" ]] || { echo "invalid cache config" >&2; exit 2; }
[[ "$(grep -c $'^1\tso5_dqcp_sp4_half_filled\t10\tweight11\t' "$cache_config")" -eq 8 ]] || { echo "cache config must have eight weight11 rows" >&2; exit 2; }
! grep -Eq 'REPLACE|\.\.\.' "$cache_config" || { echo "cache config contains placeholders" >&2; exit 2; }

root_n9="$job_root/results/clusterseu_prod_20260905_kk_n9_projected_ope"
root_z1="$job_root/results/clusterseu_prod_20260905_kk_n10_zero_s01"
root_z2="$job_root/results/clusterseu_prod_20260905_kk_n10_zero_s02"
root_z13="$job_root/results/clusterseu_prod_20260905_kk_n10_zero_s13"
root_n10="$job_root/results/clusterseu_prod_20260905_kk_n10_cached_projected_ope"
roots=("$root_n9" "$root_z1" "$root_z2" "$root_z13" "$root_n10")
[[ "$(printf '%s\n' "${roots[@]}" | LC_ALL=C sort -u | wc -l)" -eq 5 ]] || { echo "run roots are not unique" >&2; exit 2; }
for root in "${roots[@]}"; do
  [[ "$root" == "$job_root/results/clusterseu_prod_20260905_kk_"* ]] || { echo "untrusted root: $root" >&2; exit 2; }
  [[ ! -e "$root" && ! -L "$root" ]] || { echo "refuse existing root: $root" >&2; exit 2; }
done

common_export="ALL,DEPLOYMENT_MANIFEST=$deployment_manifest,DEPLOYMENT_MANIFEST_SHA256=$deployment_sha"
printf 'BATCH=%s jobs=5 maximum_simultaneous=2 excluded=%s\n' "$batch_id" "$excluded"
printf 'WAVE1 n9=%s zero1=%s\n' "$root_n9" "$root_z1"
printf 'WAVE2 zero2=%s zero13=%s afterok=zero1 capacity_barrier=afterany:n9\n' "$root_z2" "$root_z13"
printf 'WAVE3 n10=%s afterok=zero1,zero2,zero13\n' "$root_n10"
if [[ "$mode" == plan ]]; then
  echo 'PLAN_ONLY no sbatch command executed'
  exit 0
fi

if [[ "$mode" == test-only ]]; then
  sbatch --test-only --kill-on-invalid-dep=yes --exclude="$excluded" \
    --export="$common_export,RUN_ROOT=$root_n9" "$scripts/clusterseu_20260905_kk_wave1_n9.slurm.sh"
  for pair in "1:$root_z1" "2:$root_z2" "13:$root_z13"; do
    sector="${pair%%:*}"
    root="${pair#*:}"
    sbatch --test-only --kill-on-invalid-dep=yes --exclude="$excluded" \
      --export="$common_export,SECTOR=$sector,RUN_ROOT=$root" "$scripts/clusterseu_20260905_kk_zero.slurm.sh"
  done
  sbatch --test-only --kill-on-invalid-dep=yes --exclude="$excluded" \
    --export="$common_export,CACHE_CONFIG=$cache_config,ZERO1_ROOT=$root_z1,ZERO2_ROOT=$root_z2,ZERO13_ROOT=$root_z13,RUN_ROOT=$root_n10" \
    "$scripts/clusterseu_20260905_kk_wave3_n10.slurm.sh"
  echo 'SBATCH_TEST_ONLY_PASS jobs=5 no jobs submitted'
  exit 0
fi

[[ "$approval_ack" == "$batch_id" ]] || {
  echo "real submission requires --approval-ack=$batch_id" >&2
  exit 2
}
receipt="$job_root/logs/clusterseu_prod_20260905_kk_submissions.tsv"
[[ ! -e "$receipt" && ! -L "$receipt" ]] || { echo "refuse existing receipt: $receipt" >&2; exit 2; }
set -o noclobber
exec 3> "$receipt"
printf 'wave\tkind\tsector\tjob_id\trun_root\tdependency\texcluded_node\n' >&3

submit_one() {
  local wave="$1" kind="$2" sector="$3" run_root="$4" dependency="$5" template="$6" exports="$7"
  local dependency_args=() raw_id job_id
  [[ -z "$dependency" ]] || dependency_args=("--dependency=$dependency")
  raw_id="$(sbatch --parsable --kill-on-invalid-dep=yes --exclude="$excluded" \
    --export="$exports" "${dependency_args[@]}" "$template")"
  job_id="${raw_id%%;*}"
  [[ "$job_id" =~ ^[0-9]+$ ]] || { echo "ambiguous sbatch response: $raw_id; inspect queue, never retry" >&2; exit 3; }
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$wave" "$kind" "$sector" "$job_id" "$run_root" "$dependency" "$excluded" >&3
  printf '%s\n' "$job_id"
}

id_n9="$(submit_one 1 n9 0 "$root_n9" '' "$scripts/clusterseu_20260905_kk_wave1_n9.slurm.sh" "$common_export,RUN_ROOT=$root_n9")"
id_z1="$(submit_one 1 zero 1 "$root_z1" '' "$scripts/clusterseu_20260905_kk_zero.slurm.sh" "$common_export,SECTOR=1,RUN_ROOT=$root_z1")"
wave2_dependency="afterok:$id_z1,afterany:$id_n9"
sbatch --test-only --kill-on-invalid-dep=yes --exclude="$excluded" \
  --dependency="$wave2_dependency" --export="$common_export,SECTOR=2,RUN_ROOT=$root_z2" \
  "$scripts/clusterseu_20260905_kk_zero.slurm.sh"
id_z2="$(submit_one 2 zero 2 "$root_z2" "$wave2_dependency" "$scripts/clusterseu_20260905_kk_zero.slurm.sh" "$common_export,SECTOR=2,RUN_ROOT=$root_z2")"
id_z13="$(submit_one 2 zero 13 "$root_z13" "$wave2_dependency" "$scripts/clusterseu_20260905_kk_zero.slurm.sh" "$common_export,SECTOR=13,RUN_ROOT=$root_z13")"
wave3_dependency="afterok:$id_z1:$id_z2:$id_z13"
id_n10="$(submit_one 3 n10_cached 0 "$root_n10" "$wave3_dependency" "$scripts/clusterseu_20260905_kk_wave3_n10.slurm.sh" "$common_export,CACHE_CONFIG=$cache_config,ZERO1_ROOT=$root_z1,ZERO2_ROOT=$root_z2,ZERO13_ROOT=$root_z13,RUN_ROOT=$root_n10")"
exec 3>&-
printf 'SUBMITTED jobs=5 ids=%s,%s,%s,%s,%s receipt=%s maximum_simultaneous=2\n' \
  "$id_n9" "$id_z1" "$id_z2" "$id_z13" "$id_n10" "$receipt"
