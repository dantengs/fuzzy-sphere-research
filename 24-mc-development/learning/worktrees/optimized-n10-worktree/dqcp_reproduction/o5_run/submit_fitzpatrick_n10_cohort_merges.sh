#!/usr/bin/env bash
# Submit exactly one artifact-eligible merge for the existing N10 wave.
# It never submits, cancels, releases, or edits a sector job.
set -euo pipefail

mode=${1:---dry-run}
cohort=${2:-coarse}
replacement_authority=${3:--}
[[ $# -le 3 ]]
case "$mode" in --dry-run|--test-only|submit) ;; *) exit 2 ;; esac
case "$cohort" in coarse|fine) ;; *) exit 2 ;; esac

here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
merge_script="$here/fitzpatrick_n10_cohort_merge.slurm.sh"
merge_tool="$here/merge_fitzpatrick_n10_cohort_cache.py"
receipt_tool="$here/verify_fitzpatrick_n10_cohort_receipt.py"
source_gate="$here/validate_fitzpatrick_n10_cohort_sources.py"
current_wave_gate="$here/validate_fitzpatrick_n10_current_wave.py"
scontrol_gate="$here/validate_fitzpatrick_n10_cohort_merge_scontrol.py"
cohort_contract="$here/fitzpatrick_n10_cohort_contract.py"
sector_gate="$here/check_fitzpatrick_n10_fine_sector.py"
shard_gate="$here/check_fitzpatrick_sector_shard.py"
retry_contract="$here/fitzpatrick_n10_retry_contract.py"
retry_resources="$here/check_fitzpatrick_n10_fine00p_retry_resources.py"
retry_scontrol="$here/validate_fitzpatrick_n10_fine00p_retry_scontrol.py"
n67_resources="$here/check_fitzpatrick_n67_resources.py"
shared=/scratch/researcher/fuzzy_sphere_o5_paper_scale_20260829
run_parent="$shared/results/fitzpatrick_continuation_20260904"
snapshot="$shared/versions/fitz_f7e1013"
wave_tag=b5d7c7f49b076610
wave_operations="$shared/versions/fitz_f7e1013_n10resolution_${wave_tag}"
wave_control="$run_parent/n10resolution_f7e1013_${wave_tag}_control"

roots_for() {
  local selected=$1 tag
  for tag in 00p 00m 10p 10m 20p 20m 11m; do
    printf '%s\n' "$run_parent/n10${selected}_f7e1013_${wave_tag}_${tag}"
  done
}
jobs_for() {
  if [[ "$1" == coarse ]]; then printf '%s\n' 995 996 997 998 999 1000 1001
  elif [[ "$replacement_authority" != - ]]; then
    # The completed, green retry is already an artifact-gated source.  Never
    # attach the future merge to the failed superseded controller record 1002.
    printf '%s\n' 1003 1004 1005 1006 1007 1008
  else printf '%s\n' 1002 1003 1004 1005 1006 1007 1008
  fi
}
dependency_for() {
  local selected=$1 job record state
  local -a live=()
  while read -r job; do
    if record=$(scontrol show job -o "$job" 2>/dev/null); then
      state=$(sed -n 's/.* JobState=\([^ ]*\).*/\1/p' <<< "$record")
      case "$state" in
        PENDING|RUNNING|COMPLETING|COMPLETED) ;;
        *) printf 'blocked: live predecessor %s has state %s\n' "$job" "$state" >&2; return 2 ;;
      esac
      if [[ "$mode" == submit && "$state" == PENDING ]]; then
        printf 'blocked: artifact-eligible predecessor %s is still pending\n' "$job" >&2; return 2
      fi
      live+=("$job")
    fi
  done < <(jobs_for "$selected")
  if [[ "${#live[@]}" -gt 0 ]]; then
    local IFS=:
    printf 'afterok:%s\n' "${live[*]}"
  fi
}

if [[ "$mode" == --dry-run ]]; then
  bash -n "$merge_script" "$here/submit_fitzpatrick_n10_cohort_merges.sh"
  python3 -B "$current_wave_gate" --help > /dev/null
  python3 -B "$source_gate" --help > /dev/null
  printf 'mode=local-dry-run\nwave_tag=%s\ncohort=%s\nmerge_job_count=1\n' "$wave_tag" "$cohort"
  exit 0
fi

snapshot=$(realpath -e -- "$snapshot")
wave_operations=$(realpath -e -- "$wave_operations")
wave_control=$(realpath -e -- "$wave_control")
[[ "$snapshot" == "$shared/versions/fitz_f7e1013" && -f "$snapshot/snapshot.sha256" && -f "$snapshot/COMMIT" ]]
[[ "$wave_operations" == "$shared/versions/fitz_f7e1013_n10resolution_${wave_tag}" && ! -L "$wave_operations" ]]
[[ "$wave_control" == "$run_parent/n10resolution_f7e1013_${wave_tag}_control" && ! -L "$wave_control" ]]
(cd "$snapshot" && sha256sum --strict -c snapshot.sha256) > /dev/null
(cd "$wave_operations" && sha256sum --strict -c operations.sha256) > /dev/null
python3 -B "$current_wave_gate" "$wave_control/jobs.tsv" "$wave_control/start_authorized.tsv" \
  "$wave_control/pre_release.sha256" "$wave_operations/operations.sha256" > /dev/null

mapfile -t roots < <(roots_for "$cohort")
replacement_options=()
if [[ "$replacement_authority" != - ]]; then
  [[ "$cohort" == fine && -f "$replacement_authority" && ! -L "$replacement_authority" ]]
  replacement_authority=$(realpath -e -- "$replacement_authority")
  roots[0]=$(python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))["replacement"]["root"])' "$replacement_authority")
  [[ -d "${roots[0]}" && ! -L "${roots[0]}" ]]
  replacement_options=(--replacement-authority "$replacement_authority")
fi
dependency=$(dependency_for "$cohort")
dependency_label=${dependency:-none}
dependency_options=()
[[ -z "$dependency" ]] || dependency_options+=(--dependency="$dependency")

clean_env=(env)
while IFS='=' read -r variable _; do [[ "$variable" == SBATCH_* ]] && clean_env+=(-u "$variable"); done < <(env)
sbatch_clean() { "${clean_env[@]}" sbatch "$@"; }
scheduler_options=(--hold --partition=7day --nodelist=xeon8474c-512-0 --nodes=1 --ntasks=1
  --cpus-per-task=2 --mem=8G --time=12:00:00 --no-requeue "${dependency_options[@]}")

if [[ "$mode" == --test-only ]]; then
  sbatch_clean --test-only "${scheduler_options[@]}" --chdir="$snapshot" "$merge_script" \
    "$snapshot" "$wave_operations" "$run_parent/n10${cohort}_f7e1013_${wave_tag}_merge_testonly" \
    "$cohort" "${roots[@]}" "$replacement_authority" > /dev/null
  printf 'mode=remote-test-only\ncohort=%s\nmerge_job_count=1\ndependency=%s\n' \
    "$cohort" "$dependency_label"
  exit 0
fi

# The first full-data pass is deliberately before every remote mkdir/install.
# A premature or invalid submit therefore leaves no deployment/control residue.
python3 -B "$source_gate" "$snapshot" "$cohort" "$run_parent" \
  --source "00p=${roots[0]}" --source "00m=${roots[1]}" --source "10p=${roots[2]}" \
  --source "10m=${roots[3]}" --source "20p=${roots[4]}" --source "20m=${roots[5]}" \
  --source "11m=${roots[6]}" "${replacement_options[@]}" > /dev/null

if compgen -G "$run_parent/n10${cohort}_f7e1013_${wave_tag}_merge_*" > /dev/null; then
  echo "blocked: an existing ${cohort} merge root is present" >&2; exit 2
fi
active_jobs=$(squeue -h -u "$USER" -o '%i %j')
if awk -v selected="$cohort" '$2 ~ ("^o5_n10_" selected "_merge_") {found=1} END {exit !found}' <<< "$active_jobs"; then
  echo "blocked: an N10 ${cohort} merge job already exists" >&2; exit 2
fi

operation_sources=("$merge_script" "$merge_tool" "$receipt_tool" "$source_gate" "$current_wave_gate" \
  "$scontrol_gate" "$cohort_contract" "$sector_gate" "$shard_gate" \
  "$retry_contract" "$retry_resources" "$retry_scontrol" "$n67_resources" \
  "$here/submit_fitzpatrick_n10_cohort_merges.sh")
operation_manifest=$(
  for source in "${operation_sources[@]}"; do
    printf '%s  %s\n' "$(sha256sum "$source" | awk '{print $1}')" "$(basename -- "$source")"
  done
)
operation_hash=$(printf '%s\n' "$operation_manifest" | sha256sum | awk '{print $1}')
content_tag=${operation_hash:0:16}
deployment="$shared/versions/fitz_f7e1013_n10continuation_${content_tag}"
control="$run_parent/n10continuation_${cohort}_f7e1013_${wave_tag}_${content_tag}_control"
merge_root="$run_parent/n10${cohort}_f7e1013_${wave_tag}_merge_${content_tag}"
[[ ! -e "$control" && ! -L "$control" && ! -e "$merge_root" && ! -L "$merge_root" ]]

if [[ -e "$deployment" || -L "$deployment" ]]; then
  [[ ! -L "$deployment" && -d "$deployment" && -f "$deployment/operations.sha256" ]]
  [[ "$(sha256sum "$deployment/operations.sha256" | awk '{print $1}')" == "$operation_hash" ]]
  expected_names=$({ printf '%s\n' "${operation_sources[@]##*/}"; printf 'operations.sha256\n'; } | sort)
  actual_names=$(find "$deployment" -mindepth 1 -maxdepth 1 -type f -printf '%f\n' | sort)
  [[ "$actual_names" == "$expected_names" ]]
  (cd "$deployment" && sha256sum --strict -c operations.sha256) > /dev/null
else
  mkdir -- "$deployment"
  for source in "${operation_sources[@]}"; do install -m 0555 "$source" "$deployment/$(basename -- "$source")"; done
  printf '%s\n' "$operation_manifest" > "$deployment/operations.sha256"
  chmod 0444 "$deployment/operations.sha256"; chmod 0555 "$deployment"
fi

mkdir -- "$control"
job_id=
transaction_committed=false
cleanup() {
  rc=$?; trap - EXIT
  if [[ -n "$job_id" && "$transaction_committed" != true ]]; then
    scancel "$job_id" > "$control/scancel_uncommitted_merge.log" 2>&1 || true
  fi
  printf 'exit_code=%s\ntransaction_committed=%s\nphysical_accepted=false\n' \
    "$rc" "$transaction_committed" > "$control/submit_exit.meta"
  exit "$rc"
}
trap cleanup EXIT

python3 -B "$deployment/validate_fitzpatrick_n10_cohort_sources.py" \
  "$snapshot" "$cohort" "$run_parent" \
  --source "00p=${roots[0]}" --source "00m=${roots[1]}" --source "10p=${roots[2]}" \
  --source "10m=${roots[3]}" --source "20p=${roots[4]}" --source "20m=${roots[5]}" \
  --source "11m=${roots[6]}" "${replacement_options[@]}" > "$control/source_gate.json"
printf 'source_wave_operations=%s\nsource_wave_control=%s\nsource_wave_operations_sha256=%s\ncohort=%s\ndependency=%s\nphysical_accepted=false\n' \
  "$wave_operations" "$wave_control" "$(sha256sum "$wave_operations/operations.sha256" | awk '{print $1}')" \
  "$cohort" "$dependency_label" > "$control/submission.plan"

sbatch_clean --test-only "${scheduler_options[@]}" --chdir="$snapshot" \
  "$deployment/fitzpatrick_n10_cohort_merge.slurm.sh" "$snapshot" "$deployment" "$merge_root" \
  "$cohort" "${roots[@]}" "$replacement_authority" > "$control/scheduler_test_only.log"
job_id=$(sbatch_clean --parsable "${scheduler_options[@]}" --chdir="$snapshot" \
  --job-name="o5_n10_${cohort}_merge_${content_tag}" \
  --output="$control/slurm_${cohort}_%j.out" --error="$control/slurm_${cohort}_%j.err" \
  "$deployment/fitzpatrick_n10_cohort_merge.slurm.sh" "$snapshot" "$deployment" "$merge_root" \
  "$cohort" "${roots[@]}" "$replacement_authority")
job_id=${job_id%%;*}; [[ "$job_id" =~ ^[0-9]+$ ]]
printf 'cohort\tjob_id\tdependency\tmerge_root\n%s\t%s\t%s\t%s\n' \
  "$cohort" "$job_id" "$dependency_label" "$merge_root" > "$control/jobs.tsv"
scontrol show job -o "$job_id" > "$control/effective_${cohort}.scontrol"
python3 -B "$deployment/validate_fitzpatrick_n10_cohort_merge_scontrol.py" \
  "$control/effective_${cohort}.scontrol" "$dependency_label" "$cohort" "$content_tag" --held \
  > "$control/effective_${cohort}.gate"
sha256sum "$deployment/operations.sha256" "$control/submission.plan" "$control/source_gate.json" \
  "$control/scheduler_test_only.log" "$control/jobs.tsv" "$control/effective_${cohort}.scontrol" \
  "$control/effective_${cohort}.gate" > "$control/pre_release.sha256"
scontrol release "$job_id" > "$control/release_merge.log" 2>&1
scontrol show job -o "$job_id" > "$control/released_${cohort}.scontrol"
python3 -B "$deployment/validate_fitzpatrick_n10_cohort_merge_scontrol.py" \
  "$control/released_${cohort}.scontrol" "$dependency_label" "$cohort" "$content_tag" --released \
  > "$control/released_${cohort}.gate"
sha256sum "$control/pre_release.sha256" "$control/released_${cohort}.scontrol" \
  "$control/released_${cohort}.gate" > "$control/release_receipt.sha256"
transaction_committed=true
printf 'deployment=%s\ncontrol=%s\nmerge_root=%s\njob_id=%s\ncohort=%s\ndependency=%s\nphysical_accepted=false\n' \
  "$deployment" "$control" "$merge_root" "$job_id" "$cohort" "$dependency_label"
