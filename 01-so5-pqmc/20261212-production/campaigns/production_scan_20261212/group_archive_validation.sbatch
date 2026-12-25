#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --mem=4G
#SBATCH --time=01:00:00
#SBATCH --nodelist=epyc7j13-256-1
set -euo pipefail
base=/nfs/work/researcher/dqcp_pilot_20261212.vARv0M
tool=$base/archive_tools/test_group_archive_compat.py
analysis=$base/archive_tools/analyze_checkpoints.py
printf '%s  %s\n' 98b87ca70226f3abe06ae9a418b6d3a276c997c9e0c266807f88ec90dfa85d0d "$tool" | sha256sum -c -
printf '%s  %s\n' 67fed88e70e71f85bf788e4cb6d1b36257bbae4cac3947e17c25c786e5aa3dc8 "$analysis" | sha256sum -c -
export PYTHONPATH="$base/release/src:$base/archive_tools" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
/nfs/work/researcher/venv_dqcp_v2/bin/python -B "$tool"
