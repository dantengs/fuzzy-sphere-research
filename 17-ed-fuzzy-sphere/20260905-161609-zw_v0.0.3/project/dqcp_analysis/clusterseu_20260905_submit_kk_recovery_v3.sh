#!/usr/bin/env bash
# Guarded one-job submitter.  Successful jobs 93/94/96/97 are inputs only.
set -euo pipefail
mode=''; deployment_manifest=''; deployment_sha=''; cache_config=''; approval_ack=''
zero1_manifest_sha=''; zero2_manifest_sha=''; zero13_manifest_sha=''
batch_id=clusterseu_20260905_dqcp_kk_n10_wave3_recovery_v3
for arg in "$@"; do case "$arg" in
  --mode=plan|--mode=test-only|--mode=submit) mode="${arg#*=}" ;;
  --deployment-manifest=*) deployment_manifest="${arg#*=}" ;;
  --deployment-sha256=*) deployment_sha="${arg#*=}" ;;
  --cache-config=*) cache_config="${arg#*=}" ;;
  --zero1-manifest-sha256=*) zero1_manifest_sha="${arg#*=}" ;;
  --zero2-manifest-sha256=*) zero2_manifest_sha="${arg#*=}" ;;
  --zero13-manifest-sha256=*) zero13_manifest_sha="${arg#*=}" ;;
  --approval-ack=*) approval_ack="${arg#*=}" ;;
  *) echo "unknown argument: $arg" >&2; exit 2 ;;
esac; done
[[ -n "$mode" ]] || { echo "missing --mode=plan|test-only|submit" >&2; exit 2; }
job_root=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830
project_dir="$job_root/project"; scripts="$project_dir/dqcp_analysis"
root_z1="$job_root/results/clusterseu_prod_20260905_kk_n10_zero_s01"
root_z2="$job_root/results/clusterseu_prod_20260905_kk_n10_zero_s02"
root_z13="$job_root/results/clusterseu_prod_20260905_kk_n10_zero_s13"
run_root="$job_root/results/clusterseu_prod_20260905_kk_n10_cached_projected_ope_v3"
receipt="$job_root/logs/clusterseu_prod_20260905_kk_n10_wave3_recovery_v3_submission.tsv"
expected_config="$project_dir/dqcp_analysis/clusterseu_20260905_kk_cache_sources.template.tsv"
expected_manifest="$project_dir/docs/clusterseu_20260905_kk_wave3_recovery_v3_deployment.sha256"
[[ "$deployment_manifest" == "$expected_manifest" && "$cache_config" == "$expected_config" ]]
[[ "$deployment_sha" =~ ^[0-9a-f]{64}$ && -f "$deployment_manifest" && ! -L "$deployment_manifest" ]]
[[ "$(sha256sum -- "$deployment_manifest" | awk '{print $1}')" == "$deployment_sha" ]]
(cd -- "$project_dir" && sha256sum --strict -c "$deployment_manifest")
cache_pattern='^[0-9a-f]{64}  dqcp_analysis/clusterseu_20260905_kk_cache_sources\.template\.tsv$'
[[ "$(grep -Ec "$cache_pattern" "$deployment_manifest")" -eq 1 ]]
[[ "$(grep -E "$cache_pattern" "$deployment_manifest" | cut -c1-64)" == "$(sha256sum -- "$cache_config" | awk '{print $1}')" ]]
[[ ! -e "$run_root" && ! -L "$run_root" ]] || { echo "refuse existing v3 root" >&2; exit 2; }
check_zero() {
  local root="$1" sector="$2" job="$3" expected_sha="$4" actual_sha
  [[ -d "$root" && ! -L "$root" && "$expected_sha" =~ ^[0-9a-f]{64}$ ]]
  for name in SUCCESS VALIDATED sha256.txt launch.meta exit.meta; do [[ -s "$root/$name" && ! -L "$root/$name" ]]; done
  cmp -s -- "$root/SUCCESS" "$root/VALIDATED"
  grep -qx 'exit_code=0' "$root/exit.meta"; grep -qx 'validation_status=PASS' "$root/exit.meta"
  grep -qx 'kind=zero' "$root/exit.meta"; grep -qx "sector=$sector" "$root/exit.meta"; grep -qx "job_id=$job" "$root/exit.meta"
  actual_sha="$(sha256sum -- "$root/sha256.txt" | awk '{print $1}')"
  [[ "$actual_sha" == "$expected_sha" ]]; grep -qx "manifest_sha256=$actual_sha" "$root/SUCCESS"
}
check_zero "$root_z1" 1 94 "$zero1_manifest_sha"
check_zero "$root_z2" 2 96 "$zero2_manifest_sha"
check_zero "$root_z13" 13 97 "$zero13_manifest_sha"
export_spec="ALL,DEPLOYMENT_MANIFEST=$deployment_manifest,DEPLOYMENT_MANIFEST_SHA256=$deployment_sha,CACHE_CONFIG=$cache_config,ZERO1_ROOT=$root_z1,ZERO2_ROOT=$root_z2,ZERO13_ROOT=$root_z13,ZERO1_MANIFEST_SHA256=$zero1_manifest_sha,ZERO2_MANIFEST_SHA256=$zero2_manifest_sha,ZERO13_MANIFEST_SHA256=$zero13_manifest_sha,RUN_ROOT=$run_root"
printf 'RECOVERY=%s jobs=1 maximum_simultaneous=1 run_root=%s\n' "$batch_id" "$run_root"
[[ "$mode" != plan ]] || { echo 'PLAN_ONLY no sbatch executed'; exit 0; }
if [[ "$mode" == test-only ]]; then
  sbatch --test-only --kill-on-invalid-dep=yes --exclude=example-node-384-4 --export="$export_spec" "$scripts/clusterseu_20260905_kk_wave3_n10_v3.slurm.sh"
  echo 'SBATCH_TEST_ONLY_PASS jobs=1 no jobs submitted'; exit 0
fi
[[ "$approval_ack" == "$batch_id" ]] || { echo "submission requires --approval-ack=$batch_id" >&2; exit 2; }
[[ ! -e "$receipt" && ! -L "$receipt" ]] || { echo "refuse existing v3 receipt" >&2; exit 2; }
set -o noclobber; printf 'batch_id\tjob_id\trun_root\tdeployment_sha256\n' > "$receipt"
response="$(sbatch --parsable --kill-on-invalid-dep=yes --exclude=example-node-384-4 --export="$export_spec" "$scripts/clusterseu_20260905_kk_wave3_n10_v3.slurm.sh")"
[[ "$response" =~ ^[0-9]+$ ]] || { printf '%s\tAMBIGUOUS:%s\t%s\t%s\n' "$batch_id" "$response" "$run_root" "$deployment_sha" >> "$receipt"; exit 3; }
printf '%s\t%s\t%s\t%s\n' "$batch_id" "$response" "$run_root" "$deployment_sha" >> "$receipt"
printf 'SUBMITTED jobs=1 job_id=%s receipt=%s\n' "$response" "$receipt"
