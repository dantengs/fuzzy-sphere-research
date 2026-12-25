#!/usr/bin/env bash
# Submit exactly one fail-closed, cache-only N10 coarse point after a review.
# Usage: submit_fitzpatrick_n10_coarse_point.sh [--dry-run|--test-only]
set -euo pipefail

mode=${1:-submit}
[[ $# -le 1 ]]
case "$mode" in submit|--dry-run|--test-only) ;; *) echo 'usage: [--dry-run|--test-only]' >&2; exit 2;; esac

here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
job_script="$here/fitzpatrick_n10_coarse_point.slurm.sh"
receipt_tool="$here/verify_fitzpatrick_n10_merged_cache_receipt.py"
scontrol_gate="$here/validate_fitzpatrick_n10_coarse_scontrol.py"
receipt_dependency="$here/check_fitzpatrick_sector_shard.py"
reviewed_receipt="$here/fitzpatrick_n10_mergedcache_reviewed_receipt.json"
shared=/scratch/researcher/fuzzy_sphere_o5_paper_scale_20260829
numerical_snapshot="$shared/versions/fitz_f7e1013"
run_parent="$shared/results/fitzpatrick_continuation_20260904"
source_cache="$run_parent/n10scale_f7e1013_merge/mergedcache"
minimum_free_bytes=1319413953331  # 1.2 TiB

if [[ "$mode" == --dry-run ]]; then
  bash -n "$job_script" "$here/submit_fitzpatrick_n10_coarse_point.sh"
  printf 'mode=local-dry-run\nnumerical_snapshot=%s\nsource_cache=%s\ncontent_tag=requires-remote-source-receipt\njob_count=1\n' \
    "$numerical_snapshot" "$source_cache"
  exit 0
fi

# The reviewed merged cache was written by Julia 1.10.12.  This release is
# deliberately unavailable until a new Julia-1.11.7 cohort receipt exists.
if ! python3 -c 'import json,sys; r=json.load(open(sys.argv[1])); assert all(x["identity"].get("julia_version")=="1.11.7" for x in r["files"])' "$reviewed_receipt"; then
  echo 'blocked: current merged-cache receipt is not a Julia-1.11.7 cohort' >&2
  exit 2
fi

snapshot=$(realpath -e -- "$numerical_snapshot")
[[ "$snapshot" == "$numerical_snapshot" && -f "$snapshot/snapshot.sha256" && -f "$snapshot/COMMIT" ]]
[[ -d "$source_cache" && ! -L "$source_cache" ]]
[[ $(find "$source_cache" -maxdepth 1 -type f -name '*.fitzec' -printf . | wc -c) -eq 7 ]]
available_bytes=$(df -B1 --output=avail "$run_parent" | tail -n 1 | tr -cd '0-9')
[[ "$available_bytes" =~ ^[0-9]+$ && "$available_bytes" -ge "$minimum_free_bytes" ]]
(cd "$snapshot" && sha256sum --strict -c snapshot.sha256) > /dev/null

# This is the first of exactly three intentional full-cache SHA passes: here,
# immediately before numerical work, and immediately after numerical work.
# It fixes reviewed cache bytes before names are derived; no cache is staged.
source_receipt=$(python3 -B "$receipt_tool" "$source_cache" "$snapshot" \
  --expected "$reviewed_receipt" --verify-data)
source_receipt_digest=$(printf '%s' "$source_receipt" | sha256sum | awk '{print $1}')
# Paths never enter this digest.  It fixes every deployed operation artifact
# plus the reviewed source receipt, in this explicit deterministic order.
operation_sources=("$here/submit_fitzpatrick_n10_coarse_point.sh" "$job_script" "$receipt_tool" \
  "$scontrol_gate" "$receipt_dependency" "$reviewed_receipt")
operation_digests=()
for source in "${operation_sources[@]}"; do
  operation_digests+=("$(sha256sum "$source" | awk '{print $1}')")
done
content_hash=$({ printf '%s\n' "${operation_digests[@]}"; printf '%s\n' "$source_receipt_digest"; } | sha256sum | awk '{print $1}')
content_tag=${content_hash:0:16}
deployment="$shared/versions/fitz_f7e1013_n10point_${content_tag}"
control="$run_parent/n10point_f7e1013_${content_tag}_control"
output="$run_parent/n10point_f7e1013_${content_tag}_output"
[[ ! -e "$deployment" && ! -L "$deployment" ]]
[[ ! -e "$control" && ! -L "$control" ]]
[[ ! -e "$output" && ! -L "$output" ]]

# SBATCH_* environment variables are command-line defaults and can silently
# introduce arrays/dependencies/resources.  Strip every inherited instance,
# including SBATCH_ARRAY_INX and SBATCH_DEPENDENCY, without an allowlist.
clean_env=(env)
while IFS='=' read -r variable _; do
  [[ "$variable" == SBATCH_* ]] && clean_env+=(-u "$variable")
done < <(env)
sbatch_clean() { "${clean_env[@]}" sbatch "$@"; }

options=(--partition=7day --nodelist=xeon8488c-1536-0 --nodes=1 --ntasks=1
  --cpus-per-task=48 --threads-per-core=1 --exclusive --mem=1200G --time=36:00:00
  --no-requeue --hold --chdir="$snapshot" --job-name="o5_n10_point_${content_tag}")

if [[ "$mode" == --test-only ]]; then
  sbatch_clean --test-only "${options[@]}" "$job_script" "$snapshot" "$deployment" "$output" "$control"
  printf 'mode=remote-test-only\ncontent_hash=%s\nsource_receipt_sha256=%s\njob_count=1\n' "$content_hash" "$source_receipt_digest"
  exit 0
fi

mkdir -- "$deployment" "$control"
finish() {
  rc=$?
  trap - EXIT
  cancelled=false
  if [[ -n "${job_id:-}" && "${released:-false}" != true ]]; then
    scancel "$job_id" > "$control/scancel_${job_id}.log" 2>&1 || true
    cancelled=true
  fi
  printf 'exit_code=%s\nlast_phase=%s\nphysical_accepted=false\nfine_released=false\n' "$rc" "$phase" > "$control/submit_exit.meta.tmp"
  [[ "$cancelled" != true ]] || printf 'scancel_attempted_job_id=%s\n' "$job_id" >> "$control/submit_exit.meta.tmp"
  date -u +finished_utc=%Y-%m-%dT%H:%M:%SZ >> "$control/submit_exit.meta.tmp"
  mv -T -- "$control/submit_exit.meta.tmp" "$control/submit_exit.meta"
  exit "$rc"
}
phase=deployment-snapshot
trap finish EXIT
install -m 0555 "$job_script" "$deployment/fitzpatrick_n10_coarse_point.slurm.sh"
install -m 0555 "$here/submit_fitzpatrick_n10_coarse_point.sh" "$deployment/submit_fitzpatrick_n10_coarse_point.sh"
install -m 0555 "$receipt_tool" "$deployment/verify_fitzpatrick_n10_merged_cache_receipt.py"
install -m 0555 "$scontrol_gate" "$deployment/validate_fitzpatrick_n10_coarse_scontrol.py"
install -m 0555 "$receipt_dependency" "$deployment/check_fitzpatrick_sector_shard.py"
printf '%s' "$source_receipt" > "$deployment/source_cache_receipt.json"
(cd "$deployment" && sha256sum fitzpatrick_n10_coarse_point.slurm.sh submit_fitzpatrick_n10_coarse_point.sh \
  verify_fitzpatrick_n10_merged_cache_receipt.py validate_fitzpatrick_n10_coarse_scontrol.py \
  check_fitzpatrick_sector_shard.py source_cache_receipt.json > operations.sha256)
chmod 0444 "$deployment/operations.sha256" "$deployment/source_cache_receipt.json"
chmod 0555 "$deployment"

phase=control-plan
printf '%s' "$source_receipt" > "$control/source_cache_receipt.json"
printf 'content_hash=%s\nsubmit_script_sha256=%s\njob_script_sha256=%s\nreceipt_tool_sha256=%s\nscontrol_gate_sha256=%s\nreceipt_dependency_sha256=%s\nreviewed_receipt_file_sha256=%s\nsource_receipt_sha256=%s\nnumerical_snapshot=%s\ncommit=%s\nsource_cache=%s\ndeployment=%s\ncontrol=%s\noutput=%s\njob_count=1\nphysical_accepted=false\nfine_released=false\n' \
  "$content_hash" "${operation_digests[0]}" "${operation_digests[1]}" "${operation_digests[2]}" "${operation_digests[3]}" "${operation_digests[4]}" "${operation_digests[5]}" "$source_receipt_digest" "$snapshot" "$(< "$snapshot/COMMIT")" "$source_cache" "$deployment" "$control" "$output" > "$control/submission.plan"
printf 'partition\tnode\tcpus_per_task\tthreads_per_core\texclusive\tmem\ttime\tno_requeue\n7day\txeon8488c-1536-0\t48\t1\ttrue\t1200G\t36:00:00\ttrue\n' \
  > "$control/resources.tsv"
sha256sum "$control/submission.plan" "$control/resources.tsv" "$control/source_cache_receipt.json" \
  "$deployment/operations.sha256" > "$control/pre_submit.sha256"

phase=scheduler-test-only
sbatch_clean --test-only "${options[@]}" "$deployment/fitzpatrick_n10_coarse_point.slurm.sh" "$snapshot" "$deployment" "$output" "$control" \
  > "$control/scheduler_test_only.log"
phase=submit-one-n10-coarse-point
job_id=$(sbatch_clean --parsable "${options[@]}" --output="$control/slurm_%j.out" --error="$control/slurm_%j.err" \
  "$deployment/fitzpatrick_n10_coarse_point.slurm.sh" "$snapshot" "$deployment" "$output" "$control")
job_id=${job_id%%;*}
[[ "$job_id" =~ ^[0-9]+$ ]]
released=false
printf 'role\tjob_id\tnode\toutput\ncoarse-cache-only-point\t%s\txeon8488c-1536-0\t%s\n' "$job_id" "$output" > "$control/jobs.tsv"
phase=record-effective-scontrol
scontrol show job -o "$job_id" > "$control/effective_job.scontrol"
python3 -B "$deployment/validate_fitzpatrick_n10_coarse_scontrol.py" "$control/effective_job.scontrol" --held \
  > "$control/effective_job_gate.log"
sha256sum "$control/submission.plan" "$control/resources.tsv" "$control/jobs.tsv" \
  "$control/source_cache_receipt.json" "$control/effective_job.scontrol" "$deployment/operations.sha256" > "$control/post_submit.sha256"
phase=release-verified-held-job
scontrol release "$job_id" > "$control/release_${job_id}.log" 2>&1
released=true
phase=n10-coarse-cache-only-point-released
printf 'control=%s\ndeployment=%s\noutput=%s\njob_id=%s\nphysical_accepted=false\nfine_released=false\n' \
  "$control" "$deployment" "$output" "$job_id"
