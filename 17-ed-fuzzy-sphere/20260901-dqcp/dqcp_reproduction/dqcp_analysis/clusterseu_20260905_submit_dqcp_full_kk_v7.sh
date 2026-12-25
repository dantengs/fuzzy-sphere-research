#!/usr/bin/env bash
set -euo pipefail
umask 077
root=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830
project="$root/project"; analysis="$project/dqcp_analysis"
plans="$root/results/clusterseu_prod_20260905_dqcp_full_spectrum_cache_v5/plans_v6"
atlas="$root/results/clusterseu_prod_20260905_dqcp_full_spectrum_cache_v5/atlas_v6"
results="$root/results/clusterseu_prod_20260905_dqcp_full_spectrum_kk_v7"
control="$root/results/dqcp_full_spectrum_kk_control_20260905_v7"
manifest="$analysis/dqcp_full_spectrum_kk_deployment_manifest_20260905_v7.sha256"
ack_required=I_APPROVE_DQCP_FULL_SPECTRUM_KK_20260905_V7
job_id() { local raw=$1; raw=${raw%%;*}; [[ "$raw" =~ ^[0-9]+$ ]] || return 2; printf '%s' "$raw"; }
mode=test-only; ack=""
for arg in "$@"; do case "$arg" in --mode=*) mode=${arg#*=} ;; --ack=*) ack=${arg#*=} ;; *) echo "unknown argument: $arg" >&2; exit 2 ;; esac; done
[[ "$mode" == test-only || "$mode" == submit ]] || { echo "invalid mode" >&2; exit 2; }
[[ -f "$manifest" && ! -L "$manifest" && -f "$atlas/SUCCESS" && -f "$plans/SUCCESS" ]] || { echo "missing validated atlas/plan/manifest" >&2; exit 2; }
(cd "$project" && sha256sum --strict --check "$manifest")
for nm in 6 7 8 9 10; do python3 "$analysis/validate_dqcp_full_spectrum_kk_20260905_v1.py" --plan-dir="$plans/nm$nm"; done
for nm in 6 7 8; do
  export "DQCP_GENERATOR_DIR_N$nm=$analysis/full_spectrum_inputs_20260905_v1/generator_n${nm}"
  export "DQCP_CACHE_INDEX_N$nm=$atlas/nm$nm/cache_index.csv"
done
export DQCP_GENERATOR_DIR_N9="$root/results/clusterseu_prod_20260905_kk_n9_projected_ope"
export DQCP_GENERATOR_DIR_N10="$root/results/clusterseu_prod_20260905_kk_n10_cached_projected_ope_v3"
for nm in 6 7 8 9 10; do variable="DQCP_GENERATOR_DIR_N$nm"; directory=${!variable}; [[ -f "$directory/summary.csv" && -f "$directory/generator_coefficients.csv" ]] || exit 2; done
if squeue -h -o '%j' | awk '$1 ~ /^dqcp-fkk-/ {found=1} END {exit found ? 0 : 1}'; then echo "another dqcp-fkk batch exists" >&2; exit 2; fi
echo "preflight=PASS mode=$mode channels=311 shard_jobs=50 n9_light_pilot=1 n10_light_pilot=1 n10_heavy_pilot=1 physical_threads=48 reserved_node=example-node-384-4"
[[ "$mode" != test-only ]] || { [[ ! -e "$results" && ! -e "$control" ]]; exit 0; }
[[ "$ack" == "$ack_required" ]] || { echo "exact approval acknowledgement required" >&2; exit 2; }
[[ ! -e "$results" && ! -L "$results" && ! -e "$control" && ! -L "$control" ]] || { echo "immutable v7 roots exist" >&2; exit 2; }
mkdir -- "$control"
run_index="$control/run_index.csv"
printf 'nm,shard_id,run_dir\n' > "$run_index"
for nm in 6 7 8 9 10; do
  tail -n +2 "$plans/nm$nm/shard_plan.csv" | while IFS=, read -r schema model n index shard rest; do
    printf '%s,%s,%s\n' "$nm" "$shard" "$results/nm$nm/shards/$shard" >> "$run_index"
  done
done
pending="$control/submission.pending"; receipt="$control/submission.receipt"
printf 'status=SUBMITTING\ndeployment_manifest_sha256=%s\n' "$(sha256sum -- "$manifest" | awk '{print $1}')" > "$pending"
j6=$(job_id "$(sbatch --parsable --export=ALL "$analysis/clusterseu_20260905_dqcp_full_kk_n6_v7.slurm.sh")")
j7=$(job_id "$(sbatch --parsable --export=ALL "$analysis/clusterseu_20260905_dqcp_full_kk_n7_v7.slurm.sh")")
j8=$(job_id "$(sbatch --parsable --export=ALL "$analysis/clusterseu_20260905_dqcp_full_kk_n8_v7.slurm.sh")")
j9p=$(job_id "$(sbatch --parsable --array=1 --export=ALL "$analysis/clusterseu_20260905_dqcp_full_kk_n9_v7.slurm.sh")")
j9r=$(job_id "$(sbatch --parsable --array=2-10%6 --dependency=afterok:$j9p --export=ALL "$analysis/clusterseu_20260905_dqcp_full_kk_n9_v7.slurm.sh")")
j10p=$(job_id "$(sbatch --parsable --array=1 --export=ALL "$analysis/clusterseu_20260905_dqcp_full_kk_n10_light_v7.slurm.sh")")
j10r=$(job_id "$(sbatch --parsable --array=2,4-7,9-10%3 --dependency=afterok:$j10p --export=ALL "$analysis/clusterseu_20260905_dqcp_full_kk_n10_light_v7.slurm.sh")")
j10hp=$(job_id "$(sbatch --parsable --array=3 --export=ALL "$analysis/clusterseu_20260905_dqcp_full_kk_n10_heavy_v7.slurm.sh")")
j10hr=$(job_id "$(sbatch --parsable --array=8 --dependency=afterok:$j10hp --export=ALL "$analysis/clusterseu_20260905_dqcp_full_kk_n10_heavy_v7.slurm.sh")")
merge=$(job_id "$(sbatch --parsable --dependency=afterok:$j6:$j7:$j8:$j9r:$j10r:$j10hr "$analysis/clusterseu_20260905_dqcp_full_kk_merge_v7.slurm.sh")")
validate=$(job_id "$(sbatch --parsable --dependency=afterok:$merge "$analysis/clusterseu_20260905_dqcp_full_kk_validate_v7.slurm.sh")")
post=$(job_id "$(sbatch --parsable --dependency=afterok:$validate "$analysis/clusterseu_20260905_dqcp_full_kk_postprocess_v7.slurm.sh")")
printf 'status=SUBMITTED\nn6=%s\nn7=%s\nn8=%s\nn9_pilot=%s\nn9_remainder=%s\nn10_light_pilot=%s\nn10_light_remainder=%s\nn10_heavy_pilot=%s\nn10_heavy_second=%s\nmerge=%s\nvalidate=%s\npostprocess=%s\n' \
  "$j6" "$j7" "$j8" "$j9p" "$j9r" "$j10p" "$j10r" "$j10hp" "$j10hr" "$merge" "$validate" "$post" > "$pending"
mv -- "$pending" "$receipt"
echo "submit_complete receipt=$receipt"
