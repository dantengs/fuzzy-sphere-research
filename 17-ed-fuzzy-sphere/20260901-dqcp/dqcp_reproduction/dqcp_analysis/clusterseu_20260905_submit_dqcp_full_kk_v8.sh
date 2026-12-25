#!/usr/bin/env bash
set -euo pipefail
umask 077
root=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830
project="$root/project"; analysis="$project/dqcp_analysis"
plans="$root/results/clusterseu_prod_20260905_dqcp_full_spectrum_cache_v5/plans_v6"
atlas="$root/results/clusterseu_prod_20260905_dqcp_full_spectrum_cache_v5/atlas_v6"
n6n9_results="$root/results/clusterseu_prod_20260905_dqcp_full_spectrum_kk_v7"
results="$root/results/clusterseu_prod_20260905_dqcp_full_spectrum_kk_v8"
control="$root/results/dqcp_full_spectrum_kk_control_20260905_v8"
manifest="$analysis/dqcp_full_spectrum_kk_deployment_manifest_20260905_v8.sha256"
generator="$analysis/generator_n10_compat_20260905_v8"
ack_required=I_APPROVE_DQCP_FULL_SPECTRUM_KK_N10_20260905_V8
job_id() { local raw=$1; raw=${raw%%;*}; [[ "$raw" =~ ^[0-9]+$ ]] || return 2; printf '%s' "$raw"; }
mode=test-only; ack=""
for arg in "$@"; do case "$arg" in --mode=*) mode=${arg#*=} ;; --ack=*) ack=${arg#*=} ;; *) echo "unknown argument: $arg" >&2; exit 2 ;; esac; done
[[ "$mode" == test-only || "$mode" == submit ]] || { echo "invalid mode" >&2; exit 2; }
[[ -f "$manifest" && ! -L "$manifest" && -f "$generator/SUCCESS" && -f "$atlas/SUCCESS" && -f "$plans/SUCCESS" ]] || exit 2
(cd "$project" && sha256sum --strict --check "$manifest")
for nm in 6 7 8 9 10; do python3 "$analysis/validate_dqcp_full_spectrum_kk_20260905_v1.py" --plan-dir="$plans/nm$nm"; done
for nm in 6 7 8; do test "$(find "$n6n9_results/nm$nm" -name SUCCESS -type f | wc -l)" -eq 10; done
export DQCP_GENERATOR_DIR_N10="$generator"
echo "preflight=PASS mode=$mode n10_light_pilot=1 n10_heavy_pilot=1 normalized_legacy_generator=true reserved_node=example-node-384-4"
[[ "$mode" != test-only ]] || { [[ ! -e "$results" && ! -e "$control" ]]; exit 0; }
[[ "$ack" == "$ack_required" ]] || { echo "exact approval acknowledgement required" >&2; exit 2; }
[[ ! -e "$results" && ! -L "$results" && ! -e "$control" && ! -L "$control" ]] || exit 2
v7_receipt="$root/results/dqcp_full_spectrum_kk_control_20260905_v7/submission.receipt"
n9_job=$(awk -F= '$1=="n9_remainder" {print $2}' "$v7_receipt")
[[ "$n9_job" =~ ^[0-9]+$ ]] || { echo "missing v7 N9 dependency" >&2; exit 2; }
mkdir -- "$control"
run_index="$control/run_index.csv"; printf 'nm,shard_id,run_dir\n' > "$run_index"
for nm in 6 7 8 9 10; do
  source_root="$n6n9_results"; (( nm==10 )) && source_root="$results"
  tail -n +2 "$plans/nm$nm/shard_plan.csv" | while IFS=, read -r schema model n index shard rest; do
    printf '%s,%s,%s\n' "$nm" "$shard" "$source_root/nm$nm/shards/$shard" >> "$run_index"
  done
done
pending="$control/submission.pending"; receipt="$control/submission.receipt"
printf 'status=SUBMITTING\ndeployment_manifest_sha256=%s\n' "$(sha256sum -- "$manifest" | awk '{print $1}')" > "$pending"
j10p=$(job_id "$(sbatch --parsable --array=1 --export=ALL "$analysis/clusterseu_20260905_dqcp_full_kk_n10_light_v8.slurm.sh")")
j10r=$(job_id "$(sbatch --parsable --array=2,4-7,9-10%3 --dependency=afterok:$j10p --export=ALL "$analysis/clusterseu_20260905_dqcp_full_kk_n10_light_v8.slurm.sh")")
j10hp=$(job_id "$(sbatch --parsable --array=3 --export=ALL "$analysis/clusterseu_20260905_dqcp_full_kk_n10_heavy_v8.slurm.sh")")
j10hr=$(job_id "$(sbatch --parsable --array=8 --dependency=afterok:$j10hp --export=ALL "$analysis/clusterseu_20260905_dqcp_full_kk_n10_heavy_v8.slurm.sh")")
merge=$(job_id "$(sbatch --parsable --dependency=afterok:$n9_job:$j10r:$j10hr "$analysis/clusterseu_20260905_dqcp_full_kk_merge_v8.slurm.sh")")
validate=$(job_id "$(sbatch --parsable --dependency=afterok:$merge "$analysis/clusterseu_20260905_dqcp_full_kk_validate_v8.slurm.sh")")
post=$(job_id "$(sbatch --parsable --dependency=afterok:$validate "$analysis/clusterseu_20260905_dqcp_full_kk_postprocess_v8.slurm.sh")")
printf 'status=SUBMITTED\nn9_remainder_dependency=%s\nn10_light_pilot=%s\nn10_light_remainder=%s\nn10_heavy_pilot=%s\nn10_heavy_second=%s\nmerge=%s\nvalidate=%s\npostprocess=%s\n' \
  "$n9_job" "$j10p" "$j10r" "$j10hp" "$j10hr" "$merge" "$validate" "$post" > "$pending"
mv -- "$pending" "$receipt"; echo "submit_complete receipt=$receipt"
