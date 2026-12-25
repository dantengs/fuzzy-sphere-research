#!/usr/bin/env bash
#SBATCH --job-name=dqcp-fcache-merge-v6
#SBATCH --partition=normal
#SBATCH --exclude=example-node-384-4
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --no-requeue
set -euo pipefail
source /nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/project/dqcp_analysis/clusterseu_20260905_dqcp_full_cache_common_v5.sh
deployment_manifest="$analysis_dir/dqcp_full_spectrum_cache_deployment_manifest_20260905_v6.sha256"
verify_deployment
atlas="$cache_result_base/atlas_v6"
plans="$cache_result_base/plans_v6"
legacy="$analysis_dir/full_spectrum_inputs_20260905_v1"
[[ ! -e "$atlas" && ! -L "$atlas" && ! -e "$plans" && ! -L "$plans" ]] || { echo "refuse existing atlas/plans" >&2; exit 2; }
python3 "$analysis_dir/merge_dqcp_full_spectrum_cache_atlas_20260905_v4.py" \
  --cache-root="$cache_result_base" --legacy-input-root="$legacy" --outdir="$atlas"
plan_tmp="$cache_result_base/.plans_v6.tmp-${SLURM_JOB_ID:?}"
[[ ! -e "$plan_tmp" && ! -L "$plan_tmp" ]] || { echo "refuse existing plan staging" >&2; exit 2; }
mkdir -- "$plan_tmp"
for nm in 6 7 8 9 10; do
  args=(--nm="$nm" --normalized="$atlas/nm$nm/spectrum_normalized.csv" \
    --sector-states="$atlas/nm$nm/spectrum_sector_states.csv" --outdir="$plan_tmp/nm$nm" \
    --delta-max=5.5 --match-tolerance=2e-7 --quantum-tolerance=8e-4)
  if (( nm <= 8 )); then args+=(--cache-index="$atlas/nm$nm/cache_index.csv"); fi
  python3 "$analysis_dir/build_dqcp_full_spectrum_kk_plan_20260905_v1.py" "${args[@]}"
  python3 "$analysis_dir/validate_dqcp_full_spectrum_kk_20260905_v1.py" --plan-dir="$plan_tmp/nm$nm"
done
(cd "$plan_tmp" && find . -type f -print0 | sort -z | xargs -0 sha256sum) > "$plan_tmp/sha256.txt"
printf 'status=PASS\nsource_atlas_sha256=%s\n' "$(sha256sum -- "$atlas/sha256.txt" | awk '{print $1}')" > "$plan_tmp/SUCCESS"
mv -- "$plan_tmp" "$plans"
