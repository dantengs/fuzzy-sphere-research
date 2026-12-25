#!/usr/bin/env bash
#SBATCH --job-name=dqcp-fkk-post-v8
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
python3 "$analysis_dir/postprocess_dqcp_full_spectrum_kk_20260905_v1.py" \
  --merge-dir="$result_base/merged" \
  --lambda19-roots="$analysis_dir/full_spectrum_inputs_20260905_v1/bootstrap_lambda19_roots.csv" \
  --lambda19-raw57="$analysis_dir/full_spectrum_inputs_20260905_v1/bootstrap_lambda19_roots_raw57.csv" \
  --out="$result_base/merged/classification_counts.csv"
