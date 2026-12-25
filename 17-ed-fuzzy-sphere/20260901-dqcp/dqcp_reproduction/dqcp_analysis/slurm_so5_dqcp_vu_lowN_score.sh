#!/usr/bin/env bash
#SBATCH --job-name=dqcp_vu_score
#SBATCH --partition=long
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=01:00:00
#SBATCH --output=/nfs/node2/ssd/fuzzy_sphere_so5_dqcp_20260830/logs/dqcp_vu_score_%j.out
#SBATCH --error=/nfs/node2/ssd/fuzzy_sphere_so5_dqcp_20260830/logs/dqcp_vu_score_%j.err

set -euo pipefail

job_root=/nfs/node2/ssd/fuzzy_sphere_so5_dqcp_20260830
project_dir="$job_root/project"
result_root="$job_root/results/vu_lowN_holdout"

python3 "$project_dir/dqcp_analysis/score_so5_dqcp_vu_scan.py" \
  --root="$result_root" \
  --outdir="$result_root/analysis"

python3 "$project_dir/dqcp_analysis/audit_zhu_table_vi.py" \
  --paper="$project_dir/paper_reader/paper.md" \
  --reference="$project_dir/dqcp_analysis/reference/fuzzy_norb10_full_spectrum.csv" \
  --out="$result_root/analysis/zhu_table_vi_audit.csv"
