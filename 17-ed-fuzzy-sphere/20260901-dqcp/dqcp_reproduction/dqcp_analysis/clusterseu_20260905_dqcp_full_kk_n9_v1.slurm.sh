#!/usr/bin/env bash
#SBATCH --job-name=dqcp-fkk-n9-v1
#SBATCH --partition=7day
#SBATCH --constraint=amd
#SBATCH --exclude=example-node-384-4
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=256
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --mem=320G
#SBATCH --time=2-00:00:00
#SBATCH --array=1-10%4
set -euo pipefail
source /nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/project/dqcp_analysis/clusterseu_20260905_dqcp_full_kk_common_v1.sh
verify_deployment
run_full_kk_shard_v1 9
