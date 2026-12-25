#!/usr/bin/env bash

# Bounded infrastructure shakedown: N6 00m/c48, then N7 00m/c48 afterok.
# Usage: submit_fitzpatrick_n67_shakedown.sh dry-run|submit SNAPSHOT OPERATIONS LABEL
set -euo pipefail
[[ $# == 4 ]]
action=$1
snapshot=$(realpath -e -- "$2")
operations=$(realpath -e -- "$3")
label=$4

shared=/scratch/researcher/fuzzy_sphere_o5_paper_scale_20260829
run_parent="$shared/results/fitzpatrick_continuation_20260904"
case_script="$operations/fitzpatrick_n67_benchmark.slurm.sh"
node=example-node-384-1
control="$run_parent/n67opt_${label}_shakedown_control"
n6_root="$run_parent/n67opt_${label}_n6_00m_c48_shakedown"
n7_root="$run_parent/n67opt_${label}_n7_00m_c48_shakedown"

[[ "$action" == dry-run || "$action" == submit ]]
[[ "$snapshot" == "$shared/versions/fitz_f7e1013" ]]
[[ "$(dirname -- "$operations")" == "$shared/versions" ]]
[[ "${operations##*/}" =~ ^fitz_f7e1013_n67opt_[0-9a-f]{16}$ ]]
[[ "$label" =~ ^[a-z0-9][a-z0-9._-]{5,48}$ ]]
[[ -f "$case_script" && -f "$operations/operations.sha256" ]]
(cd "$operations" && sha256sum --strict -c operations.sha256)

print_plan() {
  printf 'scope=infrastructure-shakedown-only\nnode=%s\n' "$node"
  printf 'n6=N6:00m:c48:%s\n' "$n6_root"
  printf 'n7=N7:00m:c48:%s:afterok-N6\n' "$n7_root"
  printf 'physical_accepted=false\nperformance_claims=false\n'
}
if [[ "$action" == dry-run ]]; then
  print_plan
  exit 0
fi

[[ ! -e "$control" && ! -L "$control" ]]
[[ ! -e "$n6_root" && ! -L "$n6_root" ]]
[[ ! -e "$n7_root" && ! -L "$n7_root" ]]
existing=$(squeue -u "$USER" -r -h -o '%j' | awk '/^o5n67-shake-/{print; exit}')
[[ -z "$existing" ]]
[[ "$(sinfo -N -h -n "$node" -t idle -o '%N' | sort -u)" == "$node" ]]
[[ "$node" != example-node-384-4 ]]

for nm in 6 7; do
  root=$n6_root
  [[ "$nm" == 7 ]] && root=$n7_root
  sbatch --test-only --partition=short --nodelist="$node" --nodes=1 --ntasks=1 \
    --cpus-per-task=48 --threads-per-core=1 --mem=32G --time=01:00:00 --no-requeue \
    "$case_script" "$snapshot" "$operations" "$root" "$nm" sector:00m 48 -
done

mkdir -- "$control"
mkdir -- "$control/logs"
print_plan > "$control/approved_plan.txt"
printf 'job_id\trole\tnm\tsector\tcores\troot\tdependency\n' > "$control/submission.tsv"
submission_state=INIT
finish() {
  rc=$?
  trap - EXIT
  {
    printf 'exit_code=%s\nsubmission_state=%s\nphysical_accepted=false\n' "$rc" "$submission_state"
    date -u +finished_utc=%Y-%m-%dT%H:%M:%SZ
  } > "$control/submission.meta.tmp"
  mv -T -- "$control/submission.meta.tmp" "$control/submission.meta"
  exit "$rc"
}
trap finish EXIT

n6_job=$(sbatch --parsable --partition=short --nodelist="$node" --nodes=1 --ntasks=1 \
  --cpus-per-task=48 --threads-per-core=1 --mem=32G --time=01:00:00 --no-requeue \
  --job-name=o5n67-shake-n6 --output="$control/logs/%x_%j.out" \
  --error="$control/logs/%x_%j.err" \
  "$case_script" "$snapshot" "$operations" "$n6_root" 6 sector:00m 48 -)
n6_job=${n6_job%%;*}
printf '%s\tshakedown\t6\t00m\t48\t%s\t-\n' "$n6_job" "$n6_root" >> "$control/submission.tsv"
submission_state=N6_SUBMITTED

n7_job=$(sbatch --parsable --partition=short --nodelist="$node" --nodes=1 --ntasks=1 \
  --cpus-per-task=48 --threads-per-core=1 --mem=32G --time=01:00:00 --no-requeue \
  --dependency="afterok:$n6_job" --job-name=o5n67-shake-n7 \
  --output="$control/logs/%x_%j.out" --error="$control/logs/%x_%j.err" \
  "$case_script" "$snapshot" "$operations" "$n7_root" 7 sector:00m 48 -)
n7_job=${n7_job%%;*}
printf '%s\tshakedown\t7\t00m\t48\t%s\tafterok:%s\n' \
  "$n7_job" "$n7_root" "$n6_job" >> "$control/submission.tsv"
submission_state=COMPLETE
sha256sum "$control/submission.tsv" "$control/approved_plan.txt" > "$control/control.sha256"
cat "$control/submission.tsv"
