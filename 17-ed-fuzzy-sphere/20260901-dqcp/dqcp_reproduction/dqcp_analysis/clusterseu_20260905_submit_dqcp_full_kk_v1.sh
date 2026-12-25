#!/usr/bin/env bash
set -euo pipefail
umask 077

root=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830
project="$root/project"
analysis="$project/dqcp_analysis"
plans="$root/results/dqcp_full_spectrum_kk_plans_20260905_v1"
results="$root/results/clusterseu_prod_20260905_dqcp_full_spectrum_kk_v1"
manifest="$analysis/dqcp_full_spectrum_kk_deployment_manifest_20260905_v1.sha256"
ack_required=I_APPROVE_DQCP_FULL_SPECTRUM_KK_20260905_V1
job_id() { local raw=$1; raw=${raw%%;*}; [[ "$raw" =~ ^[0-9]+$ ]] || return 2; printf '%s' "$raw"; }
mode=test-only
ack=""
for arg in "$@"; do
  case "$arg" in
    --mode=*) mode=${arg#*=} ;;
    --ack=*) ack=${arg#*=} ;;
    *) echo "unknown argument: $arg" >&2; exit 2 ;;
  esac
done
[[ "$mode" == test-only || "$mode" == submit-all ]] || { echo "invalid mode" >&2; exit 2; }
[[ -f "$manifest" && ! -L "$manifest" ]] || { echo "missing deployment manifest" >&2; exit 2; }
(cd "$project" && sha256sum --strict --check "$manifest")
for nm in 6 7 8 9 10; do
  python3 "$analysis/validate_dqcp_full_spectrum_kk_20260905_v1.py" --plan-dir="$plans/nm$nm"
done
[[ ! -e "$results" ]] || { echo "immutable result root already exists" >&2; exit 2; }
free_kb=$(df -Pk "$root/results" | awk 'NR==2 {print $4}')
[[ "$free_kb" =~ ^[0-9]+$ && "$free_kb" -ge 314572800 ]] || { echo "less than 300 GiB free" >&2; exit 2; }
if squeue -h -o '%j' | awk '$1 ~ /^dqcp-fkk-/ {found=1} END {exit found ? 0 : 1}'; then
  echo "another dqcp-fkk batch job is queued/running" >&2; exit 2
fi
for nm in 6 7 8; do export "DQCP_GENERATOR_DIR_N$nm=$analysis/full_spectrum_inputs_20260905_v1/generator_n${nm}"; done
export DQCP_GENERATOR_DIR_N9="$root/results/clusterseu_prod_20260905_kk_n9_projected_ope"
export DQCP_GENERATOR_DIR_N10="$root/results/clusterseu_prod_20260905_kk_n10_cached_projected_ope_v3"
export DQCP_CACHE_INDEX_N10="$plans/nm10_cache_index.csv"
for nm in 6 7 8 9 10; do
  var="DQCP_GENERATOR_DIR_N$nm"; dir=${!var}
  [[ -f "$dir/summary.csv" && -f "$dir/generator_coefficients.csv" ]] || { echo "missing generator N=$nm" >&2; exit 2; }
done

run_index="$plans/run_index_full_v1.csv"
if [[ ! -e "$run_index" ]]; then
  temporary="$run_index.tmp.$$"
  printf 'nm,shard_id,run_dir\n' > "$temporary"
  for nm in 6 7 8 9 10; do
    tail -n +2 "$plans/nm$nm/shard_plan.csv" | while IFS=, read -r schema model n index shard rest; do
      printf '%s,%s,%s\n' "$nm" "$shard" "$results/nm$nm/shards/$shard" >> "$temporary"
    done
  done
  mv -- "$temporary" "$run_index"
fi
echo "preflight=PASS mode=$mode amd_array_tasks=48 n9_pilot_tasks=1 heavy_intel_jobs=2 n5_first_batch=0"
[[ "$mode" != test-only ]] || exit 0
[[ "$ack" == "$ack_required" ]] || { echo "exact approval acknowledgement required" >&2; exit 2; }
final_receipt="$plans/submission_all_v1.receipt"
pending_receipt="$plans/submission_all_v1.pending"
[[ ! -e "$final_receipt" ]] || { echo "submission receipt already exists" >&2; exit 2; }
[[ ! -e "$pending_receipt" ]] || { echo "an earlier submission attempt is incomplete; stop for audit" >&2; exit 2; }
printf 'status=SUBMITTING\ndeployment_manifest_sha256=%s\n' "$(sha256sum -- "$manifest" | awk '{print $1}')" > "$pending_receipt"
j6=$(job_id "$(sbatch --parsable --export=ALL "$analysis/clusterseu_20260905_dqcp_full_kk_n6_v1.slurm.sh")")
j7=$(job_id "$(sbatch --parsable --export=ALL "$analysis/clusterseu_20260905_dqcp_full_kk_n7_v1.slurm.sh")")
j8=$(job_id "$(sbatch --parsable --export=ALL "$analysis/clusterseu_20260905_dqcp_full_kk_n8_v1.slurm.sh")")
j9pilot=$(job_id "$(sbatch --parsable --array=1 --export=ALL "$analysis/clusterseu_20260905_dqcp_full_kk_n9_v1.slurm.sh")")
j9rest=$(job_id "$(sbatch --parsable --array=2-10%4 --dependency="afterok:$j9pilot" --export=ALL "$analysis/clusterseu_20260905_dqcp_full_kk_n9_v1.slurm.sh")")
j10=$(job_id "$(sbatch --parsable --export=ALL "$analysis/clusterseu_20260905_dqcp_full_kk_n10_light_v1.slurm.sh")")
# Intel jobs queue independently and wait for the node; pair (5,6) gates (15,16).
pilot=$(job_id "$(sbatch --parsable --array=3 --export=ALL "$analysis/clusterseu_20260905_dqcp_full_kk_n10_heavy_pilot_v1.slurm.sh")")
second=$(job_id "$(sbatch --parsable --array=8 --dependency="afterok:$pilot" --export=ALL "$analysis/clusterseu_20260905_dqcp_full_kk_n10_heavy_pilot_v1.slurm.sh")")
merge=$(job_id "$(sbatch --parsable --dependency="afterok:$j6:$j7:$j8:$j9rest:$j10:$second" "$analysis/clusterseu_20260905_dqcp_full_kk_merge_v1.slurm.sh")")
validate=$(job_id "$(sbatch --parsable --dependency="afterok:$merge" "$analysis/clusterseu_20260905_dqcp_full_kk_validate_merge_v1.slurm.sh")")
post=$(job_id "$(sbatch --parsable --dependency="afterok:$validate" "$analysis/clusterseu_20260905_dqcp_full_kk_postprocess_v1.slurm.sh")")
printf 'status=SUBMITTED\nn6=%s\nn7=%s\nn8=%s\nn9_pilot=%s\nn9_remainder=%s\nn10_light=%s\npilot_pair_05_06=%s\nsecond_pair_15_16=%s\nmerge=%s\nvalidate=%s\npostprocess=%s\n' "$j6" "$j7" "$j8" "$j9pilot" "$j9rest" "$j10" "$pilot" "$second" "$merge" "$validate" "$post" > "$pending_receipt"
mv -- "$pending_receipt" "$final_receipt"
echo "submit_all_complete receipt=$final_receipt"
