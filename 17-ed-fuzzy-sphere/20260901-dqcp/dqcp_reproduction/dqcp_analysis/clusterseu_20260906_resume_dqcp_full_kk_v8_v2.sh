#!/usr/bin/env bash
set -euo pipefail
umask 077

base=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830
project="$base/project"
analysis="$project/dqcp_analysis"
plans="$base/results/clusterseu_prod_20260905_dqcp_full_spectrum_cache_v5/plans_v6"
v7="$base/results/clusterseu_prod_20260905_dqcp_full_spectrum_kk_v7"
v8="$base/results/clusterseu_prod_20260905_dqcp_full_spectrum_kk_v8"
old_control="$base/results/dqcp_full_spectrum_kk_control_20260905_v8"
failed_resume_control="$base/results/dqcp_full_spectrum_kk_resume_control_20260906_v1"
resume_control="$base/results/dqcp_full_spectrum_kk_resume_control_20260906_v2"
target="$v8/nm10/shards/n10_pair_15_16"
quarantine="$v8/nm10/quarantine/n10_pair_15_16.cancelled_job429_20260906T134834+0800"
generator="$analysis/generator_n10_compat_20260905_v8"
heavy="$analysis/clusterseu_20260905_dqcp_full_kk_n10_heavy_v8.slurm.sh"
merge_script="$analysis/clusterseu_20260905_dqcp_full_kk_merge_v8.slurm.sh"
validate_script="$analysis/clusterseu_20260905_dqcp_full_kk_validate_v8.slurm.sh"
post_script="$analysis/clusterseu_20260905_dqcp_full_kk_postprocess_v8.slurm.sh"
stage_c="$base/results/dqcp_spectrum_ope_post_control_20260905_v1/payload/clusterseu_20260905_full_spectrum_ope_post_v1.slurm.sh"
stage_c_payload="$base/results/dqcp_spectrum_ope_post_control_20260905_v1/payload"
stage_c_out="$base/results/clusterseu_post_20260905_dqcp_spectrum_ope_analysis_v1"
ack_required=I_APPROVE_DQCP_FULL_SPECTRUM_KK_RESUME_20260906_V2

mode=test-only
ack=""
for arg in "$@"; do
  case "$arg" in
    --mode=*) mode=${arg#*=} ;;
    --ack=*) ack=${arg#*=} ;;
    *) echo "unknown argument: $arg" >&2; exit 2 ;;
  esac
done
[[ "$mode" == test-only || "$mode" == submit ]] || { echo "invalid mode" >&2; exit 2; }

job_id() {
  local raw=$1
  raw=${raw%%;*}
  [[ "$raw" =~ ^[0-9]+$ ]] || return 2
  printf '%s' "$raw"
}

require_regular_file() {
  [[ -f "$1" && ! -L "$1" && -s "$1" ]] || { echo "invalid file: $1" >&2; exit 2; }
}

[[ "$(id -un)" == researcher ]] || { echo "wrong job owner" >&2; exit 2; }
[[ -d "$project" && ! -L "$project" ]] || { echo "invalid project root" >&2; exit 2; }
require_regular_file "$analysis/dqcp_full_spectrum_kk_deployment_manifest_20260905_v8.sha256"
require_regular_file "$old_control/run_index.csv"
require_regular_file "$failed_resume_control/submission.receipt"
require_regular_file "$heavy"
require_regular_file "$merge_script"
require_regular_file "$validate_script"
require_regular_file "$post_script"
require_regular_file "$stage_c"
require_regular_file "$stage_c_payload/sha256.txt"
[[ -d "$generator" && ! -L "$generator" ]] || { echo "invalid N=10 generator directory" >&2; exit 2; }
grep -qx 'status=PASS' "$generator/SUCCESS"
grep -qx 'n10_heavy_second=513' "$failed_resume_control/submission.receipt"

if squeue -h -u researcher -o '%j' | grep -Eq '^(dqcp-fkk-|dqcp-spectrum-ope-post-v1$)'; then
  echo "conflicting DQCP writer already queued" >&2
  squeue -u researcher -o '%18i|%36j|%10T|%24R' >&2
  exit 2
fi

(cd "$project" && sha256sum --strict --check "$analysis/dqcp_full_spectrum_kk_deployment_manifest_20260905_v8.sha256" >/dev/null)
source "$analysis/clusterseu_20260905_dqcp_full_kk_common_v8.sh"
verify_deployment >/dev/null
verify_runtime_v2 >/dev/null

for nm in 6 7 8 9 10; do
  python3 "$analysis/validate_dqcp_full_spectrum_kk_20260905_v1.py" \
    --plan-dir="$plans/nm$nm" >/dev/null
done

[[ "$(($(wc -l < "$old_control/run_index.csv") - 1))" -eq 50 ]] || {
  echo "run index must contain exactly 50 shards" >&2
  exit 2
}

reused=0
target_seen=0
while IFS=, read -r nm shard run_dir; do
  [[ "$nm" =~ ^(6|7|8|9|10)$ ]] || { echo "bad N in run index" >&2; exit 2; }
  [[ "$shard" =~ ^n[0-9]+_pair_[0-9][0-9]_[0-9][0-9]$ ]] || { echo "bad shard id" >&2; exit 2; }
  expected_base="$v7"
  [[ "$nm" == 10 ]] && expected_base="$v8"
  expected="$expected_base/nm$nm/shards/$shard"
  [[ "$run_dir" == "$expected" ]] || { echo "run-index path mismatch: $run_dir" >&2; exit 2; }
  if [[ "$shard" == n10_pair_15_16 ]]; then
    [[ "$nm" == 10 && "$run_dir" == "$target" ]] || { echo "bad resume target" >&2; exit 2; }
    target_seen=$((target_seen + 1))
    continue
  fi
  require_regular_file "$run_dir/SUCCESS"
  require_regular_file "$run_dir/VALIDATED"
  require_regular_file "$run_dir/sha256.txt"
  grep -qx 'status=PASS' "$run_dir/SUCCESS"
  grep -qx 'status=PASS' "$run_dir/VALIDATED"
  (cd "$run_dir" && sha256sum --strict --check sha256.txt >/dev/null)
  python3 "$analysis/validate_dqcp_full_spectrum_kk_20260905_v1.py" \
    --plan-dir="$plans/nm$nm" --shard-id="$shard" --run-dir="$run_dir" >/dev/null
  reused=$((reused + 1))
done < <(tail -n +2 "$old_control/run_index.csv")
[[ "$reused" -eq 49 && "$target_seen" -eq 1 ]] || { echo "unexpected shard inventory" >&2; exit 2; }

[[ ! -e "$target" && ! -L "$target" ]] || { echo "retry target must be absent" >&2; exit 2; }
[[ -d "$quarantine" && ! -L "$quarantine" ]] || { echo "missing quarantined job-429 evidence" >&2; exit 2; }
grep -qx 'slurm_job_id=429' "$quarantine/launch.meta"
grep -qx 'slurm_array_task_id=8' "$quarantine/launch.meta"
grep -qx 'exit_code=1' "$quarantine/exit.meta"
grep -qx 'validation_status=NOT_RUN' "$quarantine/exit.meta"
[[ ! -e "$v8/merged" && ! -L "$v8/merged" ]] || { echo "refuse existing merge root" >&2; exit 2; }
[[ ! -e "$stage_c_out" && ! -L "$stage_c_out" ]] || { echo "refuse existing Stage-C output root" >&2; exit 2; }

grep -qx 'status=PASS' "$base/results/clusterseu_prod_20260905_dqcp_full_spectrum_cache_v5/atlas_v6/SUCCESS"
grep -qx 'status=PASS' "$base/results/clusterseu_prod_20260905_kk_n9_projected_ope/SUCCESS"
grep -qx 'status=PASS' "$base/results/clusterseu_prod_20260905_kk_n10_cached_projected_ope_v3/SUCCESS"
(cd "$base/results/clusterseu_prod_20260905_kk_n9_projected_ope" && sha256sum --strict --check sha256.txt >/dev/null)
(cd "$base/results/clusterseu_prod_20260905_kk_n10_cached_projected_ope_v3" && sha256sum --strict --check sha256.txt >/dev/null)
(cd "$stage_c_payload" && sha256sum --strict --check sha256.txt >/dev/null)

echo "preflight=PASS mode=$mode owner=researcher reused_validated_shards=$reused retry_after_environment_failure=513 resume_target=n10_pair_15_16 reserved_node=example-node-384-4"
[[ "$mode" == submit ]] || exit 0
[[ "$ack" == "$ack_required" ]] || { echo "exact approval acknowledgement required" >&2; exit 2; }
[[ ! -e "$resume_control" && ! -L "$resume_control" ]] || { echo "resume control already exists" >&2; exit 2; }

mkdir -- "$resume_control"
mkdir -- "$resume_control/payload"
cp -- "$0" "$resume_control/payload/$(basename "$0")"
sha256sum -- "$resume_control/payload/$(basename "$0")" > "$resume_control/payload/sha256.txt"
pending="$resume_control/submission.pending"
receipt="$resume_control/submission.receipt"
printf 'status=SUBMITTING\nstarted_at=%s\nprevious_environment_failure=513\nquarantine=%s\nreused_validated_shards=%s\n' \
  "$(date -Is)" "$quarantine" "$reused" > "$pending"

export DQCP_GENERATOR_DIR_N10="$generator"
heavy_job=$(job_id "$(sbatch --parsable --array=8 --export=ALL "$heavy")")
merge_job=$(job_id "$(sbatch --parsable --dependency=afterok:$heavy_job "$merge_script")")
validate_job=$(job_id "$(sbatch --parsable --dependency=afterok:$merge_job "$validate_script")")
post_job=$(job_id "$(sbatch --parsable --dependency=afterok:$validate_job "$post_script")")
stage_c_job=$(job_id "$(sbatch --parsable --dependency=afterok:$post_job "$stage_c")")

printf 'status=SUBMITTED\nsubmitted_at=%s\nowner=researcher\nmodel_id=so5_dqcp_sp4_half_filled\nresult_root=%s\nreused_validated_shards=%s\nquarantine=%s\nprevious_environment_failure=513\nn10_heavy_second=%s\nmerge=%s\nvalidate=%s\npostprocess=%s\nstage_c=%s\ndependency_chain=%s>%s>%s>%s>%s\nreserved_node=example-node-384-4\n' \
  "$(date -Is)" "$v8" "$reused" "$quarantine" "$heavy_job" "$merge_job" "$validate_job" "$post_job" "$stage_c_job" \
  "$heavy_job" "$merge_job" "$validate_job" "$post_job" "$stage_c_job" > "$pending"
mv -- "$pending" "$receipt"
echo "submit_complete receipt=$receipt heavy=$heavy_job merge=$merge_job validate=$validate_job post=$post_job stage_c=$stage_c_job"
