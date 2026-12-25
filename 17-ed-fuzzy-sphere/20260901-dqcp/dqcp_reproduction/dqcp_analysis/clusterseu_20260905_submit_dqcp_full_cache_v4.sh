#!/usr/bin/env bash
set -euo pipefail
umask 077

root=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830
project="$root/project"
analysis="$project/dqcp_analysis"
old_plans="$root/results/dqcp_full_spectrum_kk_plans_20260905_v1"
results="$root/results/clusterseu_prod_20260905_dqcp_full_spectrum_cache_v4"
manifest="$analysis/dqcp_full_spectrum_cache_deployment_manifest_20260905_v4.sha256"
seed="$analysis/dqcp_full_spectrum_cache_seed_n6_20260905_v4.csv"
ack_required=I_APPROVE_DQCP_FULL_SPECTRUM_CACHE_20260905_V4

job_id() {
  local raw=$1
  raw=${raw%%;*}
  [[ "$raw" =~ ^[0-9]+$ ]] || return 2
  printf '%s' "$raw"
}

mode=test-only
ack=""
for arg in "$@"; do
  case "$arg" in
    --mode=*) mode=${arg#*=} ;;
    --ack=*) ack=${arg#*=} ;;
    *) echo "unknown argument: $arg" >&2; exit 2 ;;
  esac
done
[[ "$mode" == test-only || "$mode" == pilot-only || "$mode" == submit-after-pilot ]] || { echo "invalid mode" >&2; exit 2; }
[[ -f "$manifest" && ! -L "$manifest" && -f "$seed" && ! -L "$seed" ]] || { echo "missing manifest/seed" >&2; exit 2; }
(cd "$project" && sha256sum --strict --check "$manifest")
for nm in 6 7 8; do
  python3 "$analysis/validate_dqcp_full_spectrum_kk_20260905_v1.py" --plan-dir="$old_plans/nm$nm"
  export "DQCP_GENERATOR_DIR_N$nm=$analysis/full_spectrum_inputs_20260905_v1/generator_n${nm}"
done
export DQCP_CACHE_INDEX_N6="$seed"
for nm in 6 7 8; do
  variable="DQCP_GENERATOR_DIR_N$nm"; directory=${!variable}
  [[ -f "$directory/summary.csv" && -f "$directory/generator_coefficients.csv" ]] || { echo "missing generator N=$nm" >&2; exit 2; }
done
free_kb=$(df -Pk "$root/results" | awk 'NR==2 {print $4}')
[[ "$free_kb" =~ ^[0-9]+$ && "$free_kb" -ge 104857600 ]] || { echo "less than 100 GiB free" >&2; exit 2; }
if squeue -h -o '%j' | awk '$1 ~ /^dqcp-fcache-/ {found=1} END {exit found ? 0 : 1}'; then
  echo "another dqcp-fcache batch is queued/running" >&2
  exit 2
fi
echo "preflight=PASS mode=$mode new_pair_jobs=29 reused_pair_jobs=1 physical_threads_per_job=48 reserved_node=example-node-384-4"
[[ "$mode" != test-only ]] || { [[ ! -e "$results" ]]; exit 0; }
[[ "$ack" == "$ack_required" ]] || { echo "exact approval acknowledgement required" >&2; exit 2; }

if [[ "$mode" == pilot-only ]]; then
  [[ ! -e "$results" && ! -L "$results" ]] || { echo "immutable v4 result root already exists" >&2; exit 2; }
  receipt="$old_plans/submission_full_cache_pilot_v4.receipt"
  [[ ! -e "$receipt" ]] || { echo "pilot receipt already exists" >&2; exit 2; }
  pilot=$(job_id "$(sbatch --parsable --array=1 --export=ALL "$analysis/clusterseu_20260905_dqcp_full_cache_n6_v4.slurm.sh")")
  printf 'status=SUBMITTED\nn6_pair_01_02=%s\nseed_cache_count=2\n' "$pilot" > "$receipt"
  echo "pilot_submit_complete job=$pilot receipt=$receipt"
  exit 0
fi

pilot_success="$results/nm6/shards/n6_pair_01_02/SUCCESS"
[[ -f "$pilot_success" && ! -L "$pilot_success" ]] || { echo "independently validated v4 pilot is required" >&2; exit 2; }
receipt="$old_plans/submission_full_cache_all_v4.receipt"
pending="$old_plans/submission_full_cache_all_v4.pending"
[[ ! -e "$receipt" && ! -e "$pending" ]] || { echo "v4 remainder receipt exists/incomplete" >&2; exit 2; }
printf 'status=SUBMITTING\ndeployment_manifest_sha256=%s\n' "$(sha256sum -- "$manifest" | awk '{print $1}')" > "$pending"
j6=$(job_id "$(sbatch --parsable --array=2-10%9 --export=ALL "$analysis/clusterseu_20260905_dqcp_full_cache_n6_v4.slurm.sh")")
j7=$(job_id "$(sbatch --parsable --array=1-10%10 --export=ALL "$analysis/clusterseu_20260905_dqcp_full_cache_n7_v4.slurm.sh")")
j8=$(job_id "$(sbatch --parsable --array=1-10%10 --export=ALL "$analysis/clusterseu_20260905_dqcp_full_cache_n8_v4.slurm.sh")")
merge=$(job_id "$(sbatch --parsable --dependency=afterok:$j6:$j7:$j8 --export=ALL "$analysis/clusterseu_20260905_dqcp_full_cache_merge_v4.slurm.sh")")
printf 'status=SUBMITTED\nn6_remainder=%s\nn7_all=%s\nn8_all=%s\natlas_and_plan_merge=%s\nnew_pair_jobs=29\nreused_pair_jobs=1\n' \
  "$j6" "$j7" "$j8" "$merge" > "$pending"
mv -- "$pending" "$receipt"
echo "submit_all_complete receipt=$receipt"
