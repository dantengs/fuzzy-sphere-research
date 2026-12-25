#!/usr/bin/env bash
# Guarded one-job submitter for the already-approved N=10 wave-3 recovery.
# It never resubmits successful predecessor jobs 93/94/96/97.

set -euo pipefail
mode=''
batch_id=clusterseu_20260905_dqcp_kk_n10_wave3_recovery_v2
deployment_manifest=''
deployment_sha=''
cache_config=''
approval_ack=''
zero1_manifest_sha=''
zero2_manifest_sha=''
zero13_manifest_sha=''
for arg in "$@"; do
  case "$arg" in
    --mode=plan|--mode=test-only|--mode=submit) mode="${arg#*=}" ;;
    --deployment-manifest=*) deployment_manifest="${arg#*=}" ;;
    --deployment-sha256=*) deployment_sha="${arg#*=}" ;;
    --cache-config=*) cache_config="${arg#*=}" ;;
    --zero1-manifest-sha256=*) zero1_manifest_sha="${arg#*=}" ;;
    --zero2-manifest-sha256=*) zero2_manifest_sha="${arg#*=}" ;;
    --zero13-manifest-sha256=*) zero13_manifest_sha="${arg#*=}" ;;
    --approval-ack=*) approval_ack="${arg#*=}" ;;
    *) echo "unknown argument: $arg" >&2; exit 2 ;;
  esac
done
[[ -n "$mode" ]] || {
  echo "usage: $0 --mode=plan|test-only|submit --deployment-manifest=PATH --deployment-sha256=HEX --cache-config=PATH --zero1-manifest-sha256=HEX --zero2-manifest-sha256=HEX --zero13-manifest-sha256=HEX [--approval-ack=$batch_id]" >&2
  exit 2
}

job_root=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830
project_dir="$job_root/project"
scripts="$project_dir/dqcp_analysis"
excluded=example-node-384-4
root_z1="$job_root/results/clusterseu_prod_20260905_kk_n10_zero_s01"
root_z2="$job_root/results/clusterseu_prod_20260905_kk_n10_zero_s02"
root_z13="$job_root/results/clusterseu_prod_20260905_kk_n10_zero_s13"
run_root="$job_root/results/clusterseu_prod_20260905_kk_n10_cached_projected_ope_v2"
receipt="$job_root/logs/clusterseu_prod_20260905_kk_n10_wave3_recovery_v2_submission.tsv"
expected_cache_config="$project_dir/dqcp_analysis/clusterseu_20260905_kk_cache_sources.template.tsv"
cache_relative=dqcp_analysis/clusterseu_20260905_kk_cache_sources.template.tsv

[[ "$deployment_manifest" == "$project_dir/docs/clusterseu_20260905_kk_wave3_recovery_v2_deployment.sha256" ]]
[[ "$deployment_sha" =~ ^[0-9a-f]{64}$ ]] || { echo "invalid deployment hash" >&2; exit 2; }
[[ -f "$deployment_manifest" && ! -L "$deployment_manifest" ]] || { echo "invalid deployment manifest" >&2; exit 2; }
[[ "$(sha256sum -- "$deployment_manifest" | awk '{print $1}')" == "$deployment_sha" ]] || { echo "deployment anchor mismatch" >&2; exit 2; }
(cd -- "$project_dir" && sha256sum --strict -c "$deployment_manifest")
[[ "$cache_config" == "$expected_cache_config" ]] || { echo "cache config path is outside allowlist" >&2; exit 2; }
[[ -f "$cache_config" && ! -L "$cache_config" ]] || { echo "invalid cache config" >&2; exit 2; }
[[ "$(grep -c $'^1\tso5_dqcp_sp4_half_filled\t10\tweight11\t' "$cache_config")" -eq 8 ]] || { echo "cache config must have eight weight11 rows" >&2; exit 2; }
cache_line_pattern='^[0-9a-f]{64}  dqcp_analysis/clusterseu_20260905_kk_cache_sources\.template\.tsv$'
[[ "$(grep -Ec "$cache_line_pattern" "$deployment_manifest")" -eq 1 ]] || {
  echo "deployment manifest must bind the canonical cache config exactly once" >&2
  exit 2
}
listed_cache_sha="$(grep -E "$cache_line_pattern" "$deployment_manifest" | cut -c1-64)"
actual_cache_sha="$(sha256sum -- "$cache_config" | awk '{print $1}')"
[[ "$listed_cache_sha" == "$actual_cache_sha" ]] || { echo "cache config/deployment digest mismatch" >&2; exit 2; }
[[ ! -e "$run_root" && ! -L "$run_root" ]] || { echo "refuse existing v2 recovery root" >&2; exit 2; }
for digest in "$zero1_manifest_sha" "$zero2_manifest_sha" "$zero13_manifest_sha"; do
  [[ "$digest" =~ ^[0-9a-f]{64}$ ]] || { echo "invalid zero manifest allowlist digest" >&2; exit 2; }
done

check_zero_predecessor() {
  local root="$1" sector="$2" expected_job="$3" expected_manifest_sha="$4" manifest_sha
  [[ -d "$root" && ! -L "$root" ]] || { echo "missing zero predecessor $sector" >&2; return 2; }
  for name in SUCCESS VALIDATED sha256.txt launch.meta exit.meta; do
    [[ -f "$root/$name" && ! -L "$root/$name" && -s "$root/$name" ]] || {
      echo "zero predecessor $sector lacks $name" >&2
      return 2
    }
  done
  cmp -s -- "$root/SUCCESS" "$root/VALIDATED" || { echo "zero predecessor markers differ" >&2; return 2; }
  grep -qx 'exit_code=0' "$root/exit.meta"
  grep -qx 'validation_status=PASS' "$root/exit.meta"
  grep -qx 'kind=zero' "$root/exit.meta"
  grep -qx "sector=$sector" "$root/exit.meta"
  grep -qx "job_id=$expected_job" "$root/exit.meta"
  manifest_sha="$(sha256sum -- "$root/sha256.txt" | awk '{print $1}')"
  [[ "$manifest_sha" == "$expected_manifest_sha" ]] || {
    echo "zero predecessor $sector manifest digest is outside allowlist" >&2
    return 2
  }
  grep -qx "manifest_sha256=$manifest_sha" "$root/SUCCESS"
}
check_zero_predecessor "$root_z1" 1 94 "$zero1_manifest_sha"
check_zero_predecessor "$root_z2" 2 96 "$zero2_manifest_sha"
check_zero_predecessor "$root_z13" 13 97 "$zero13_manifest_sha"

export_spec="ALL,DEPLOYMENT_MANIFEST=$deployment_manifest,DEPLOYMENT_MANIFEST_SHA256=$deployment_sha,CACHE_CONFIG=$cache_config,ZERO1_ROOT=$root_z1,ZERO2_ROOT=$root_z2,ZERO13_ROOT=$root_z13,ZERO1_MANIFEST_SHA256=$zero1_manifest_sha,ZERO2_MANIFEST_SHA256=$zero2_manifest_sha,ZERO13_MANIFEST_SHA256=$zero13_manifest_sha,RUN_ROOT=$run_root"
printf 'RECOVERY=%s jobs=1 maximum_simultaneous=1 excluded=%s run_root=%s\n' "$batch_id" "$excluded" "$run_root"
if [[ "$mode" == plan ]]; then
  echo 'PLAN_ONLY predecessors gated; no sbatch command executed'
  exit 0
fi
if [[ "$mode" == test-only ]]; then
  sbatch --test-only --kill-on-invalid-dep=yes --exclude="$excluded" \
    --export="$export_spec" "$scripts/clusterseu_20260905_kk_wave3_n10_v2.slurm.sh"
  echo 'SBATCH_TEST_ONLY_PASS jobs=1 no jobs submitted'
  exit 0
fi

[[ "$approval_ack" == "$batch_id" ]] || {
  echo "recovery submission requires --approval-ack=$batch_id" >&2
  exit 2
}
[[ ! -e "$receipt" && ! -L "$receipt" ]] || { echo "refuse existing recovery receipt" >&2; exit 2; }
set -o noclobber
printf 'batch_id\tjob_id\trun_root\tdeployment_sha256\n' > "$receipt"
response="$(sbatch --parsable --kill-on-invalid-dep=yes --exclude="$excluded" \
  --export="$export_spec" "$scripts/clusterseu_20260905_kk_wave3_n10_v2.slurm.sh")"
[[ "$response" =~ ^[0-9]+$ ]] || {
  printf '%s\tAMBIGUOUS:%s\t%s\t%s\n' "$batch_id" "$response" "$run_root" "$deployment_sha" >> "$receipt"
  echo "ambiguous sbatch response; inspect queue and receipt, do not rerun" >&2
  exit 3
}
printf '%s\t%s\t%s\t%s\n' "$batch_id" "$response" "$run_root" "$deployment_sha" >> "$receipt"
printf 'SUBMITTED jobs=1 job_id=%s receipt=%s maximum_simultaneous=1\n' "$response" "$receipt"
