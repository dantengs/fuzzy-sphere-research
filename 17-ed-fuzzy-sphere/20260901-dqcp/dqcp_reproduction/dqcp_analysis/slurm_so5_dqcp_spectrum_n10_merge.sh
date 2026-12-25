#!/usr/bin/env bash
#SBATCH --job-name=dqcp_spec_merge
#SBATCH --partition=node1long
#SBATCH --nodelist=node1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=01:00:00
#SBATCH --output=/nfs/node2/ssd/fuzzy_sphere_so5_dqcp_20260830/logs/dqcp_spec_merge_%j.out
#SBATCH --error=/nfs/node2/ssd/fuzzy_sphere_so5_dqcp_20260830/logs/dqcp_spec_merge_%j.err

set -euo pipefail

job_root=/nfs/node2/ssd/fuzzy_sphere_so5_dqcp_20260830
project_dir="$job_root/project"
result_root="$job_root/results/nm10_spectrum"

python3 "$project_dir/dqcp_analysis/merge_so5_dqcp_sectors.py" \
  "$result_root/sectors" \
  --expected-sectors=20 \
  --out="$result_root/so5_nm10_full_spectrum.csv"
