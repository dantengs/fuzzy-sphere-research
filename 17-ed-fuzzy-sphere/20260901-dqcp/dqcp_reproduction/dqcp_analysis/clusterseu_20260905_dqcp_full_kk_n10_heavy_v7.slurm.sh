#!/usr/bin/env bash
#SBATCH --job-name=dqcp-fkk-n10-heavy-v7
#SBATCH --partition=7day
#SBATCH --constraint=intel
#SBATCH --exclude=example-node-384-4
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=96
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --mem=450G
#SBATCH --time=4-00:00:00
#SBATCH --no-requeue
#SBATCH --array=3,8%1
set -euo pipefail
source /nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/project/dqcp_analysis/clusterseu_20260905_dqcp_full_kk_common_v7.sh
verify_deployment; verify_runtime_v2; run_full_kk_shard_v1 10
