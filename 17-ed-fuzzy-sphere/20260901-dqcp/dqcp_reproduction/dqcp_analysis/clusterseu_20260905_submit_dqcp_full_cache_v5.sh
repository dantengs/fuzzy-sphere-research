#!/usr/bin/env bash
set -euo pipefail
umask 077
root=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830
project="$root/project"; analysis="$project/dqcp_analysis"
old_plans="$root/results/dqcp_full_spectrum_kk_plans_20260905_v1"
results="$root/results/clusterseu_prod_20260905_dqcp_full_spectrum_cache_v5"
manifest="$analysis/dqcp_full_spectrum_cache_deployment_manifest_20260905_v5.sha256"
ack_required=I_APPROVE_DQCP_FULL_SPECTRUM_CACHE_20260905_V5

job_id() { local raw=$1; raw=${raw%%;*}; [[ "$raw" =~ ^[0-9]+$ ]] || return 2; printf '%s' "$raw"; }
mode=test-only; ack=""
for arg in "$@"; do case "$arg" in --mode=*) mode=${arg#*=} ;; --ack=*) ack=${arg#*=} ;; *) echo "unknown argument: $arg" >&2; exit 2 ;; esac; done
[[ "$mode" == test-only || "$mode" == pilot-only || "$mode" == submit-after-pilot ]] || { echo "invalid mode" >&2; exit 2; }
[[ -f "$manifest" && ! -L "$manifest" ]] || { echo "missing v5 manifest" >&2; exit 2; }
(cd "$project" && sha256sum --strict --check "$manifest")
for nm in 6 7 8; do
  python3 "$analysis/validate_dqcp_full_spectrum_kk_20260905_v1.py" --plan-dir="$old_plans/nm$nm"
  export "DQCP_GENERATOR_DIR_N$nm=$analysis/full_spectrum_inputs_20260905_v1/generator_n${nm}"
  export "DQCP_CACHE_INDEX_N$nm=$analysis/dqcp_full_spectrum_cache_recovery_n${nm}_20260905_v5.csv"
  variable="DQCP_CACHE_INDEX_N$nm"; [[ -f "${!variable}" && ! -L "${!variable}" ]] || { echo "missing recovery index N=$nm" >&2; exit 2; }
done
if squeue -h -o '%j' | awk '$1 ~ /^dqcp-fcache-/ {found=1} END {exit found ? 0 : 1}'; then
  echo "another dqcp-fcache batch is queued/running" >&2; exit 2
fi
echo "preflight=PASS mode=$mode recovery_pairs=17 recompute_pairs=13 oversolve_states=96 physical_threads_per_job=48 reserved_node=example-node-384-4"
[[ "$mode" != test-only ]] || { [[ ! -e "$results" ]]; exit 0; }
[[ "$ack" == "$ack_required" ]] || { echo "exact approval acknowledgement required" >&2; exit 2; }
if [[ "$mode" == pilot-only ]]; then
  [[ ! -e "$results" && ! -L "$results" ]] || { echo "immutable v5 result root exists" >&2; exit 2; }
  receipt="$old_plans/submission_full_cache_pilot_v5.receipt"; [[ ! -e "$receipt" ]] || exit 2
  pilot=$(job_id "$(sbatch --parsable --array=7 --export=ALL "$analysis/clusterseu_20260905_dqcp_full_cache_n6_v5.slurm.sh")")
  printf 'status=SUBMITTED\nn6_pair_13_14=%s\n' "$pilot" > "$receipt"
  echo "pilot_submit_complete job=$pilot receipt=$receipt"; exit 0
fi
pilot_success="$results/nm6/shards/n6_pair_13_14/SUCCESS"
[[ -f "$pilot_success" && ! -L "$pilot_success" ]] || { echo "validated v5 degeneracy pilot required" >&2; exit 2; }
receipt="$old_plans/submission_full_cache_all_v5.receipt"; pending="$old_plans/submission_full_cache_all_v5.pending"
[[ ! -e "$receipt" && ! -e "$pending" ]] || { echo "v5 remainder receipt exists/incomplete" >&2; exit 2; }
printf 'status=SUBMITTING\ndeployment_manifest_sha256=%s\n' "$(sha256sum -- "$manifest" | awk '{print $1}')" > "$pending"
j6=$(job_id "$(sbatch --parsable --array=1-6,8-10%9 --export=ALL "$analysis/clusterseu_20260905_dqcp_full_cache_n6_v5.slurm.sh")")
j7=$(job_id "$(sbatch --parsable --array=1-10%10 --export=ALL "$analysis/clusterseu_20260905_dqcp_full_cache_n7_v5.slurm.sh")")
j8=$(job_id "$(sbatch --parsable --array=1-10%10 --export=ALL "$analysis/clusterseu_20260905_dqcp_full_cache_n8_v5.slurm.sh")")
merge=$(job_id "$(sbatch --parsable --dependency=afterok:$j6:$j7:$j8 --export=ALL "$analysis/clusterseu_20260905_dqcp_full_cache_merge_v5.slurm.sh")")
printf 'status=SUBMITTED\nn6_remainder=%s\nn7_all=%s\nn8_all=%s\natlas_and_plan_merge=%s\nrecovery_pairs=17\nrecompute_pairs=13\n' \
  "$j6" "$j7" "$j8" "$merge" > "$pending"
mv -- "$pending" "$receipt"
echo "submit_all_complete receipt=$receipt"
