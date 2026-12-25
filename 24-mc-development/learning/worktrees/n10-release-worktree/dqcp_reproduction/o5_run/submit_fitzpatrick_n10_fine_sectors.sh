#!/usr/bin/env bash
# Submit fourteen independent Julia-1.11.7 N10 resolution sectors, all held.
set -euo pipefail

mode=${1:-submit}
[[ $# -le 1 ]]
case "$mode" in submit|--dry-run|--test-only) ;; *) exit 2 ;; esac

here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
job_script="$here/fitzpatrick_n10_fine_sector.slurm.sh"
sector_gate="$here/check_fitzpatrick_n10_fine_sector.py"
scontrol_gate="$here/validate_fitzpatrick_n10_fine_scontrol.py"
shared_gate="$here/check_fitzpatrick_sector_shard.py"
submitter="$here/submit_fitzpatrick_n10_fine_sectors.sh"
shared=/scratch/researcher/fuzzy_sphere_o5_paper_scale_20260829
snapshot="$shared/versions/fitz_f7e1013"
run_parent="$shared/results/fitzpatrick_continuation_20260904"
minimum_free_bytes=1319413953331
flex_nodes='example-node-384-[1-2],xeon8474c-512-[0-1]'
cohorts=(coarse fine)
sectors=(00p 00m 10p 10m 20p 20m 11m)

node_for() {
  case "$1:$2" in
    coarse:00m) echo xeon8474c-512-0 ;;
    coarse:00p) echo xeon8474c-512-1 ;;
    fine:00m) echo xeon8488c-1536-0 ;;
    *) echo "$flex_nodes" ;;
  esac
}

memory_for() {
  case "$1:$2" in
    coarse:00m) echo 420G ;;
    coarse:00p) echo 330G ;;
    fine:00m) echo 1200G ;;
    fine:00p) echo 330G ;;
    *) echo 300G ;;
  esac
}

if [[ "$mode" == --dry-run ]]; then
  bash -n "$job_script" "$submitter"
  printf 'mode=local-dry-run\nsnapshot=%s\njob_count=14\n' "$snapshot"
  exit 0
fi

snapshot=$(realpath -e -- "$snapshot")
[[ "$snapshot" == "$shared/versions/fitz_f7e1013" ]]
[[ -f "$snapshot/snapshot.sha256" && -f "$snapshot/COMMIT" ]]
available_bytes=$(df -B1 --output=avail "$run_parent" | tail -n 1 | tr -cd '0-9')
[[ "$available_bytes" =~ ^[0-9]+$ && "$available_bytes" -ge "$minimum_free_bytes" ]]
(cd "$snapshot" && sha256sum --strict -c snapshot.sha256) > /dev/null

content_tag=$(
  {
    for source in "$job_script" "$sector_gate" "$scontrol_gate" "$shared_gate" "$submitter"; do
      sha256sum "$source" | awk '{print $1}'
    done
  } | sha256sum | awk '{print substr($1,1,16)}'
)
deployment="$shared/versions/fitz_f7e1013_n10resolution_${content_tag}"
control="$run_parent/n10resolution_f7e1013_${content_tag}_control"
[[ ! -e "$deployment" && ! -L "$deployment" ]]
[[ ! -e "$control" && ! -L "$control" ]]

declare -a planned_roots=()
for cohort in "${cohorts[@]}"; do
  for sector in "${sectors[@]}"; do
    root="$run_parent/n10${cohort}_f7e1013_${content_tag}_${sector}"
    [[ ! -e "$root" && ! -L "$root" ]]
    planned_roots+=("$root")
  done
done
[[ "${#planned_roots[@]}" -eq 14 ]]

clean_env=(env)
while IFS='=' read -r variable _; do
  [[ "$variable" == SBATCH_* ]] && clean_env+=(-u "$variable")
done < <(env)
sbatch_clean() { "${clean_env[@]}" sbatch "$@"; }

submit_one() {
  local cohort=$1
  local sector=$2
  local script=$3
  shift 3
  local node memory root
  node=$(node_for "$cohort" "$sector")
  memory=$(memory_for "$cohort" "$sector")
  root="$run_parent/n10${cohort}_f7e1013_${content_tag}_${sector}"
  sbatch_clean "$@" --hold --partition=7day --nodelist="$node" \
    --nodes=1 --ntasks=1 --cpus-per-task=48 --threads-per-core=1 \
    --exclusive --mem="$memory" --time=7-00:00:00 --no-requeue \
    --chdir="$snapshot" --job-name="o5_n10${cohort}_${sector}_${content_tag}" \
    "$script" "$snapshot" "$root" "$cohort" "$sector" "$node" "$memory" "$deployment" "$control"
}

if [[ "$mode" == --test-only ]]; then
  for cohort in "${cohorts[@]}"; do
    for sector in "${sectors[@]}"; do
      submit_one "$cohort" "$sector" "$job_script" --test-only
    done
  done
  printf 'mode=remote-test-only\njob_count=14\n'
  exit 0
fi

mkdir -- "$deployment" "$control"
declare -A job_id=()
declare -a job_ids=()
authorization="$control/start_authorized.tsv"
authorization_marker="$authorization.complete.sha256"
finish() {
  rc=$?
  trap - EXIT
  committed=false
  if [[ -f "$authorization" && ! -L "$authorization" &&
        -f "$authorization_marker" && ! -L "$authorization_marker" ]]; then
    marker_digest=$(< "$authorization_marker")
    data_digest=$(sha256sum "$authorization" | awk '{print $1}')
    [[ "$marker_digest" == "$data_digest" ]] && committed=true
  fi
  if [[ "$committed" != true && "${#job_ids[@]}" -gt 0 ]]; then
    scancel "${job_ids[@]}" > "$control/scancel_unauthorized.log" 2>&1 || true
  fi
  printf 'exit_code=%s\nauthorization_committed=%s\nphysical_accepted=false\n' "$rc" "$committed" \
    > "$control/submit_exit.meta"
  exit "$rc"
}
trap finish EXIT

install -m 0555 "$job_script" "$deployment/fitzpatrick_n10_fine_sector.slurm.sh"
install -m 0555 "$sector_gate" "$deployment/check_fitzpatrick_n10_fine_sector.py"
install -m 0555 "$scontrol_gate" "$deployment/validate_fitzpatrick_n10_fine_scontrol.py"
install -m 0555 "$shared_gate" "$deployment/check_fitzpatrick_sector_shard.py"
install -m 0555 "$submitter" "$deployment/submit_fitzpatrick_n10_fine_sectors.sh"
for cohort in "${cohorts[@]}"; do
  for sector in "${sectors[@]}"; do
    printf '%s\t%s\t%s\t%s\t%s\n' "$cohort" "$sector" \
      "$(node_for "$cohort" "$sector")" "$(memory_for "$cohort" "$sector")" \
      "$run_parent/n10${cohort}_f7e1013_${content_tag}_${sector}"
  done
done > "$deployment/plan.tsv"
(cd "$deployment" && sha256sum \
  fitzpatrick_n10_fine_sector.slurm.sh check_fitzpatrick_n10_fine_sector.py \
  validate_fitzpatrick_n10_fine_scontrol.py check_fitzpatrick_sector_shard.py \
  submit_fitzpatrick_n10_fine_sectors.sh plan.tsv > operations.sha256)
chmod 0444 "$deployment/operations.sha256" "$deployment/plan.tsv"
chmod 0555 "$deployment"

deployed_job="$deployment/fitzpatrick_n10_fine_sector.slurm.sh"
for cohort in "${cohorts[@]}"; do
  for sector in "${sectors[@]}"; do
    key="$cohort:$sector"
    job_id[$key]=$(submit_one "$cohort" "$sector" "$deployed_job" --parsable \
      --output="$control/slurm_${cohort}_${sector}_%j.out" \
      --error="$control/slurm_${cohort}_${sector}_%j.err")
    job_id[$key]=${job_id[$key]%%;*}
    [[ "${job_id[$key]}" =~ ^[0-9]+$ ]]
    job_ids+=("${job_id[$key]}")
    printf '%s\t%s\t%s\t%s\t%s\n' "$cohort" "$sector" "${job_id[$key]}" \
      "$(node_for "$cohort" "$sector")" "$(memory_for "$cohort" "$sector")"
  done
done > "$control/jobs.tsv"
[[ "${#job_ids[@]}" -eq 14 ]]

for cohort in "${cohorts[@]}"; do
  for sector in "${sectors[@]}"; do
    key="$cohort:$sector"
    node=$(node_for "$cohort" "$sector")
    memory=$(memory_for "$cohort" "$sector")
    scontrol show job -o "${job_id[$key]}" > "$control/effective_${cohort}_${sector}.scontrol"
    python3 -B "$deployment/validate_fitzpatrick_n10_fine_scontrol.py" \
      "$control/effective_${cohort}_${sector}.scontrol" "$node" "$memory" --held \
      > "$control/effective_${cohort}_${sector}.gate"
  done
done
sha256sum "$deployment/operations.sha256" "$control/jobs.tsv" \
  "$control"/effective_*.scontrol "$control"/effective_*.gate > "$control/pre_release.sha256"

scontrol release "${job_ids[@]}" > "$control/release_all.log" 2>&1
for cohort in "${cohorts[@]}"; do
  for sector in "${sectors[@]}"; do
    key="$cohort:$sector"
    node=$(node_for "$cohort" "$sector")
    memory=$(memory_for "$cohort" "$sector")
    scontrol show job -o "${job_id[$key]}" > "$control/released_${cohort}_${sector}.scontrol"
    python3 -B "$deployment/validate_fitzpatrick_n10_fine_scontrol.py" \
      "$control/released_${cohort}_${sector}.scontrol" "$node" "$memory" --released \
      > "$control/released_${cohort}_${sector}.gate"
  done
done

[[ ! -e "$authorization" && ! -L "$authorization" ]]
[[ ! -e "$authorization_marker" && ! -L "$authorization_marker" ]]
authorization_tmp=$(mktemp "$control/.start_authorized.tsv.XXXXXXXX")
marker_tmp=$(mktemp "$control/.start_authorized.sha256.XXXXXXXX")
printf 'pre_release_sha256\t%s\n' "$(sha256sum "$control/pre_release.sha256" | awk '{print $1}')" \
  > "$authorization_tmp"
for cohort in "${cohorts[@]}"; do
  for sector in "${sectors[@]}"; do
    printf '%s\t%s\t%s\n' "$cohort" "$sector" "${job_id[$cohort:$sector]}" \
      >> "$authorization_tmp"
  done
done
sha256sum "$authorization_tmp" | awk '{print $1}' > "$marker_tmp"
chmod 0444 "$authorization_tmp" "$marker_tmp"
ln -- "$authorization_tmp" "$authorization"
ln -- "$marker_tmp" "$authorization_marker"
rm -- "$authorization_tmp" "$marker_tmp" || true

printf 'deployment=%s\ncontrol=%s\njob_count=14\nphysical_accepted=false\n' "$deployment" "$control"
