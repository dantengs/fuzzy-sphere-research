#!/usr/bin/env bash
# Submit the recoverable N10 coarse-sector wave and its exact afterok merge.
# Usage: SNAPSHOT PILOT_ROOT RUN_LABEL
set -euo pipefail
[[ $# == 3 ]]
shared=/scratch/researcher/fuzzy_sphere_o5_paper_scale_20260829
snapshot=$(realpath -e -- "$1")
pilot=$(realpath -e -- "$2")
label=$3
run_parent="$shared/results/fitzpatrick_continuation_20260904"
logs="$shared/logs"
[[ "$(dirname -- "$snapshot")" == "$shared/versions" && "${snapshot##*/}" =~ ^fitz_[0-9a-f]+$ ]]
[[ "$(dirname -- "$pilot")" == "$run_parent" && "${pilot##*/}" == n10pilot_86f951b ]]
[[ "$label" =~ ^[A-Za-z0-9._-]+$ && "$label" != . && "$label" != .. ]]
[[ -f "$snapshot/snapshot.sha256" && -f "$snapshot/COMMIT" ]]
mkdir -p -- "$logs"
control="$run_parent/n10scale_${label}_control"
[[ ! -e "$control" && ! -L "$control" ]]
roots=(
  "$run_parent/n10scale_${label}_00m"
  "$run_parent/n10scale_${label}_10p"
  "$run_parent/n10scale_${label}_10m"
  "$run_parent/n10scale_${label}_20p"
  "$run_parent/n10scale_${label}_20m"
  "$run_parent/n10scale_${label}_11m"
  "$run_parent/n10scale_${label}_merge"
)
for root in "${roots[@]}"; do [[ ! -e "$root" && ! -L "$root" ]]; done
mkdir -- "$control"
phase=preflight
finish() {
  rc=$?
  trap - EXIT
  printf 'exit_code=%s\nlast_phase=%s\n' "$rc" "$phase" > "$control/submit_exit.meta.tmp"
  date -u +finished_utc=%Y-%m-%dT%H:%M:%SZ >> "$control/submit_exit.meta.tmp"
  mv -T -- "$control/submit_exit.meta.tmp" "$control/submit_exit.meta"
  exit "$rc"
}
trap finish EXIT
(cd "$snapshot" && sha256sum --strict -c snapshot.sha256) > "$control/snapshot_verification.log"
sector_script="$snapshot/dqcp_reproduction/o5_run/fitzpatrick_n10_sector.slurm.sh"
merge_script="$snapshot/dqcp_reproduction/o5_run/fitzpatrick_n10_merge.slurm.sh"
commit=$(< "$snapshot/COMMIT")
printf 'snapshot=%s\ncommit=%s\npilot=%s\nlabel=%s\nphysical_accepted=false\nfine_released=false\n' \
  "$snapshot" "$commit" "$pilot" "$label" > "$control/submission.plan"
date -u +planned_utc=%Y-%m-%dT%H:%M:%SZ >> "$control/submission.plan"
printf '00m\t%s\txeon8474c-512-0\t450G\t48\n10p\t%s\texample-node-384-0\t300G\t48\n10m\t%s\texample-node-384-1\t300G\t48\n20p\t%s\texample-node-384-2\t300G\t48\n20m\t%s\texample-node-384-3\t300G\t48\n11m\t%s\texample-node-384-0\t300G\t48\nmerge\t%s\txeon8474c-512-0\t8G\t2\n' \
  "${roots[0]}" "${roots[1]}" "${roots[2]}" "${roots[3]}" "${roots[4]}" "${roots[5]}" "${roots[6]}" \
  > "$control/resources.tsv"

common=(--partition=7day --exclusive --threads-per-core=1 --no-requeue --time=2-00:00:00 --chdir="$snapshot")
phase=scheduler-dry-run
sbatch --test-only "${common[@]}" --nodelist=xeon8474c-512-0 --cpus-per-task=48 --mem=450G \
  "$sector_script" "$snapshot" "${roots[0]}" 00m > "$control/dryrun_00m.log"
for item in "10p:1:0" "10m:2:1" "20p:3:2" "20m:4:3" "11m:5:0"; do
  IFS=: read -r tag index node <<< "$item"
  sbatch --test-only "${common[@]}" --nodelist="example-node-384-$node" --cpus-per-task=48 --mem=300G \
    "$sector_script" "$snapshot" "${roots[$index]}" "$tag" > "$control/dryrun_$tag.log"
done
sbatch --test-only --partition=7day --nodelist=xeon8474c-512-0 --nodes=1 --ntasks=1 \
  --cpus-per-task=2 --mem=8G --time=12:00:00 --no-requeue --chdir="$snapshot" \
  "$merge_script" "$snapshot" "${roots[6]}" "$pilot" "${roots[0]}" "${roots[1]}" \
  "${roots[2]}" "${roots[3]}" "${roots[4]}" "${roots[5]}" > "$control/dryrun_merge.log"

phase=submit-sectors
jobs="$control/jobs.tsv.tmp"
printf 'role\tjob_id\tdependency\tnode\tresult_root\n' > "$jobs"
submit_sector() {
  local tag=$1 root=$2 node=$3 memory=$4 dependency=${5:-}
  local options=("${common[@]}" --nodelist="$node" --cpus-per-task=48 --mem="$memory"
    --job-name="o5_n10_${tag}_${label}" --output="$logs/o5_n10_${tag}_${label}_%j.out"
    --error="$logs/o5_n10_${tag}_${label}_%j.err")
  [[ -z "$dependency" ]] || options+=(--dependency="$dependency")
  local submitted
  submitted=$(sbatch --parsable "${options[@]}" "$sector_script" "$snapshot" "$root" "$tag")
  printf '%s\n' "${submitted%%;*}"
}
job_00m=$(submit_sector 00m "${roots[0]}" xeon8474c-512-0 450G)
printf '00m\t%s\tnone\txeon8474c-512-0\t%s\n' "$job_00m" "${roots[0]}" >> "$jobs"
job_10p=$(submit_sector 10p "${roots[1]}" example-node-384-0 300G)
printf '10p\t%s\tnone\texample-node-384-0\t%s\n' "$job_10p" "${roots[1]}" >> "$jobs"
job_10m=$(submit_sector 10m "${roots[2]}" example-node-384-1 300G)
printf '10m\t%s\tnone\texample-node-384-1\t%s\n' "$job_10m" "${roots[2]}" >> "$jobs"
job_20p=$(submit_sector 20p "${roots[3]}" example-node-384-2 300G)
printf '20p\t%s\tnone\texample-node-384-2\t%s\n' "$job_20p" "${roots[3]}" >> "$jobs"
job_20m=$(submit_sector 20m "${roots[4]}" example-node-384-3 300G)
printf '20m\t%s\tnone\texample-node-384-3\t%s\n' "$job_20m" "${roots[4]}" >> "$jobs"
job_11m=$(submit_sector 11m "${roots[5]}" example-node-384-0 300G "afterok:$job_10p")
printf '11m\t%s\tafterok:%s\texample-node-384-0\t%s\n' "$job_11m" "$job_10p" "${roots[5]}" >> "$jobs"

phase=submit-afterok-merge
merge_dependency="afterok:$job_00m:$job_10p:$job_10m:$job_20p:$job_20m:$job_11m"
job_merge=$(sbatch --parsable --partition=7day --nodelist=xeon8474c-512-0 --nodes=1 --ntasks=1 \
  --cpus-per-task=2 --mem=8G --time=12:00:00 --no-requeue --chdir="$snapshot" \
  --dependency="$merge_dependency" --job-name="o5_n10_merge_${label}" \
  --output="$logs/o5_n10_merge_${label}_%j.out" --error="$logs/o5_n10_merge_${label}_%j.err" \
  "$merge_script" "$snapshot" "${roots[6]}" "$pilot" "${roots[0]}" "${roots[1]}" \
  "${roots[2]}" "${roots[3]}" "${roots[4]}" "${roots[5]}")
job_merge=${job_merge%%;*}
printf 'merge\t%s\t%s\txeon8474c-512-0\t%s\n' "$job_merge" "$merge_dependency" "${roots[6]}" >> "$jobs"
mv -T -- "$jobs" "$control/jobs.tsv"
sha256sum "$control/submission.plan" "$control/resources.tsv" "$control/jobs.tsv" > "$control/small_artifacts.sha256"

phase=verify-effective-jobs
for job in "$job_00m" "$job_10p" "$job_10m" "$job_20p" "$job_20m" "$job_11m" "$job_merge"; do
  scontrol show job -o "$job"
done > "$control/effective_jobs.txt"
grep -F "JobId=$job_11m" "$control/effective_jobs.txt" | grep -F "Dependency=afterok:$job_10p" > /dev/null
merge_effective=$(grep -F "JobId=$job_merge" "$control/effective_jobs.txt")
for dependency in "$job_00m" "$job_10p" "$job_10m" "$job_20p" "$job_20m" "$job_11m"; do
  grep -F "$dependency" <<< "$merge_effective" > /dev/null
done
! grep -F afterany "$control/effective_jobs.txt" > /dev/null
while IFS= read -r allocation_field; do
  [[ "$allocation_field" != *example-node-384-4* ]]
done < <(grep -oE '(^| )(NodeList|ReqNodeList)=[^ ]+' "$control/effective_jobs.txt")
phase=n10-coarse-scale-submitted-and-verified
printf 'control=%s\n00m=%s\n10p=%s\n10m=%s\n20p=%s\n20m=%s\n11m=%s\nmerge=%s\nmerge_dependency=%s\nphysical_accepted=false\nfine_released=false\n' \
  "$control" "$job_00m" "$job_10p" "$job_10m" "$job_20p" "$job_20m" "$job_11m" "$job_merge" "$merge_dependency"
