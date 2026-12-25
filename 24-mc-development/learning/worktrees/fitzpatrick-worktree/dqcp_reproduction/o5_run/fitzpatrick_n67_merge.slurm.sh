#!/usr/bin/env bash

# SNAPSHOT OPERATIONS FRESH_MERGED_CACHE NM TAG=SHARD_ROOT ... (exact seven)
set -euo pipefail
[[ $# == 11 ]]

snapshot=$(realpath -e -- "$1")
operations=$(realpath -e -- "$2")
destination=$3
nm=$4
shift 4
sources=("$@")

shared=/scratch/researcher/fuzzy_sphere_o5_paper_scale_20260829
run_parent="$shared/results/fitzpatrick_continuation_20260904"
[[ "$snapshot" == "$shared/versions/fitz_f7e1013" ]]
[[ "$(dirname -- "$operations")" == "$shared/versions" ]]
[[ "${operations##*/}" =~ ^fitz_f7e1013_n67opt_[0-9a-f]{16}$ ]]
[[ "$nm" == 6 || "$nm" == 7 ]]
[[ "$(realpath -e -- "$(dirname -- "$destination")")" == "$run_parent" ]]
[[ "${destination##*/}" =~ ^n67opt_[A-Za-z0-9._-]+_n[67]_mergedcache$ ]]
[[ ! -e "$destination" && ! -L "$destination" ]]
[[ "${#sources[@]}" -eq 7 ]]
[[ "$(hostname -s)" != example-node-384-4 ]]

nfs_device=$(stat -c %d "$run_parent")
nfs_mount_identity=$(findmnt -rn -o FSTYPE,SOURCE,TARGET \
  | awk '$1 ~ /^nfs/ && $3 == "/nfs/work" {print; found=1} END {if (!found) exit 1}')
[[ -n "$nfs_mount_identity" ]]
for source_spec in "${sources[@]}"; do
  source_root=${source_spec#*=}
  [[ "$source_root" != "$source_spec" && -d "$source_root/cache" && ! -L "$source_root/cache" ]]
  [[ "$(stat -c %d "$source_root/cache")" == "$nfs_device" ]]
done

log_root="${destination}_merge_control"
[[ ! -e "$log_root" && ! -L "$log_root" ]]
mkdir -- "$log_root"
phase=source-verification
finish() {
  rc=$?
  trap - EXIT
  {
    printf 'exit_code=%s\nlast_phase=%s\nphysical_accepted=false\n' "$rc" "$phase"
    date -u +finished_utc=%Y-%m-%dT%H:%M:%SZ
  } > "$log_root/exit.meta.tmp"
  mv -T -- "$log_root/exit.meta.tmp" "$log_root/exit.meta"
  exit "$rc"
}
trap finish EXIT

(cd "$snapshot" && sha256sum --strict -c snapshot.sha256) > "$log_root/source_verification.log"
(cd "$operations" && sha256sum --strict -c operations.sha256) > "$log_root/operations_verification.log"
scontrol show job -o "$SLURM_JOB_ID" > "$log_root/effective_job.scontrol"
{
  printf 'job_id=%s\nnode=%s\nnm=%s\nsnapshot=%s\noperations=%s\ndestination=%s\n' \
    "$SLURM_JOB_ID" "$(hostname -s)" "$nm" "$snapshot" "$operations" "$destination"
  printf 'nfs_mount_identity=%s\n' "$nfs_mount_identity"
  printf 'physical_accepted=false\n'
  date -u +started_utc=%Y-%m-%dT%H:%M:%SZ
} > "$log_root/launch.meta"

phase=exact-seven-merge
project="$snapshot/dqcp_reproduction"
PYTHONPATH="$operations:$project/o5_run" python3 -B \
  "$operations/merge_fitzpatrick_n67_benchmark_cache.py" \
  "$destination" "$snapshot" "$nm" \
  --source "${sources[0]}" --source "${sources[1]}" --source "${sources[2]}" \
  --source "${sources[3]}" --source "${sources[4]}" --source "${sources[5]}" \
  --source "${sources[6]}" > "$log_root/merge.log"

phase=merged-cache-self-check
[[ -f "$destination/merge_manifest.json" && -f "$destination/merge_manifest.json.complete.sha256" ]]
(
  cd "$destination"
  [[ $(find . -maxdepth 1 -type f -name '*.fitzec' -printf . | wc -c) -eq 7 ]]
  [[ $(find . -maxdepth 1 -type f -name '*.fitzec.complete.sha256' -printf . | wc -c) -eq 7 ]]
  printf '%s  %s\n' "$(< merge_manifest.json.complete.sha256)" merge_manifest.json | sha256sum --strict -c -
) > "$log_root/merged_cache_check.log"
chmod 0555 -- "$destination"
phase=merge-completed
