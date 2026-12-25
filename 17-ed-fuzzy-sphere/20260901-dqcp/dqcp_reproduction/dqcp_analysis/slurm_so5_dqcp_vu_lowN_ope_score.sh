#!/usr/bin/env bash
#SBATCH --job-name=dqcp_vu_ope_score
#SBATCH --partition=node0long
#SBATCH --nodelist=node0
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=01:00:00
#SBATCH --output=/nfs/node2/ssd/fuzzy_sphere_so5_dqcp_20260830/logs/dqcp_vu_ope_score_%j.out
#SBATCH --error=/nfs/node2/ssd/fuzzy_sphere_so5_dqcp_20260830/logs/dqcp_vu_ope_score_%j.err

set -euo pipefail

job_root=/nfs/node2/ssd/fuzzy_sphere_so5_dqcp_20260830
project_dir="$job_root/project"
result_root="$job_root/results/vu_lowN_holdout"

python3 "$project_dir/dqcp_analysis/summarize_so5_dqcp_vu_ope.py" \
  --root="$result_root" \
  --outdir="$result_root/analysis"
