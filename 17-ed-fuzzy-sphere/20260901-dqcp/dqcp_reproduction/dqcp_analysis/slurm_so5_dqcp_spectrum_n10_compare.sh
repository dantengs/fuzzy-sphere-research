#!/usr/bin/env bash
#SBATCH --job-name=dqcp_spec_compare
#SBATCH --partition=node1long
#SBATCH --nodelist=node1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=01:00:00
#SBATCH --output=/nfs/node2/ssd/fuzzy_sphere_so5_dqcp_20260830/logs/dqcp_spec_compare_%j.out
#SBATCH --error=/nfs/node2/ssd/fuzzy_sphere_so5_dqcp_20260830/logs/dqcp_spec_compare_%j.err

set -euo pipefail

job_root=/nfs/node2/ssd/fuzzy_sphere_so5_dqcp_20260830
project_dir="$job_root/project"
result_root="$job_root/results/nm10_spectrum"

python3 "$project_dir/dqcp_analysis/compare_n10_full_spectrum.py" \
  --reference "$project_dir/dqcp_analysis/reference/fuzzy_norb10_full_spectrum.csv" \
  --computed "$result_root/so5_nm10_full_spectrum.csv" \
  --output "$result_root/so5_nm10_full_spectrum_comparison.csv" \
  --summary "$result_root/so5_nm10_full_spectrum_summary.csv"
