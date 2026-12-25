#!/usr/bin/env bash
#SBATCH --job-name=dqcp_ope10_atlas_build
#SBATCH --partition=node0long
#SBATCH --nodelist=node0
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=/nfs/node2/ssd/fuzzy_sphere_so5_dqcp_20260830/logs/dqcp_ope10_atlas_build_%j.out
#SBATCH --error=/nfs/node2/ssd/fuzzy_sphere_so5_dqcp_20260830/logs/dqcp_ope10_atlas_build_%j.err

set -euo pipefail
job_root=/nfs/node2/ssd/fuzzy_sphere_so5_dqcp_20260830
project_dir="$job_root/project"
result_dir="$job_root/results/nm10_ope_block"
edge_dir="$result_dir/atlas_edges"
atlas_dir="$result_dir/ope_atlas"

python3 "$project_dir/dqcp_analysis/build_ope_atlas.py" \
  --spectra "$result_dir"/weight11_sector_*.csv \
  --matrix-elements "$edge_dir"/density_edges_nm10_*.csv \
  --output-dir "$atlas_dir"
