#!/bin/bash
#SBATCH --job-name=dqcp_n5_12_merge
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=00:20:00
#SBATCH --output=/nfs/work/researcher/DQCP_PQMC_20261202/results/n5_12_projection_scaled/logs/slurm_%j_merge.out
#SBATCH --error=/nfs/work/researcher/DQCP_PQMC_20261202/results/n5_12_projection_scaled/logs/slurm_%j_merge.err

set -euo pipefail

export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
export MPLBACKEND=Agg

WORKDIR=/nfs/work/researcher/DQCP_PQMC_20261202
PYTHON=/nfs/work/researcher/dqcp_dmrg/venv_block2/bin/python

cd "${WORKDIR}"

echo "=== MERGING ALL N=5..12 SHARDS AND BUILDING ED COMPARISON ==="
echo "JOB_ID=${SLURM_JOB_ID:-none} NODE=$(hostname) START_TIME=$(date -Is)"

"${PYTHON}" -u cluster/run_n5_12_ed_benchmark.py --merge-shards
"${PYTHON}" -u scripts/compare_n5_12_ed.py --data-dir results/n5_12_projection_scaled

echo "END_TIME=$(date -Is)"
