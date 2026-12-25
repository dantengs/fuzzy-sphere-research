#!/usr/bin/env bash
#SBATCH --job-name=dqcp-fkk-validate-v7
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
source /nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/project/dqcp_analysis/clusterseu_20260905_dqcp_full_kk_common_v7.sh
verify_deployment
python3 "$analysis_dir/validate_dqcp_full_spectrum_kk_merge_20260905_v1.py" --merge-dir="$result_base/merged" --publish
cp -- "$result_base/merged/VALIDATED" "$result_base/merged/SUCCESS"
