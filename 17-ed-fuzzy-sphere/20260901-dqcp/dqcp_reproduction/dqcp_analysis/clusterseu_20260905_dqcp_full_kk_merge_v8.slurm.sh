#!/usr/bin/env bash
#SBATCH --job-name=dqcp-fkk-merge-v8
#SBATCH --partition=normal
#SBATCH --exclude=example-node-384-4
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --no-requeue
set -euo pipefail
source /nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/project/dqcp_analysis/clusterseu_20260905_dqcp_full_kk_common_v8.sh
verify_deployment
merge_root="$result_base/merged"
[[ ! -e "$merge_root" && ! -L "$merge_root" ]] || { echo "refuse existing merge root" >&2; exit 2; }
python3 "$analysis_dir/merge_dqcp_full_spectrum_kk_20260905_v1.py" \
  --plan-dir="$plan_base/nm6" --plan-dir="$plan_base/nm7" --plan-dir="$plan_base/nm8" \
  --plan-dir="$plan_base/nm9" --plan-dir="$plan_base/nm10" \
  --run-index="$job_root/results/dqcp_full_spectrum_kk_control_20260905_v8/run_index.csv" \
  --existing-classified="$analysis_dir/full_spectrum_inputs_20260905_v1/n6_n8_existing_171_classified.csv" \
  --outdir="$merge_root"
