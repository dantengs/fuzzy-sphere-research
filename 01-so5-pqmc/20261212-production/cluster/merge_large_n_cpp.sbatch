#!/bin/bash
#SBATCH --job-name=dqcp_large_n_merge
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=00:20:00
#SBATCH --output=/nfs/work/researcher/DQCP_PQMC_20261202_cpp/results/large_n_cpp/logs/slurm_%j_merge.out
#SBATCH --error=/nfs/work/researcher/DQCP_PQMC_20261202_cpp/results/large_n_cpp/logs/slurm_%j_merge.err

set -euo pipefail

export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
export MPLBACKEND=Agg

WORKDIR=/nfs/work/researcher/DQCP_PQMC_20261202_cpp
PYTHON=/nfs/work/researcher/dqcp_dmrg/venv_block2/bin/python

cd "${WORKDIR}"

echo "=== MERGING ALL LARGE-N (16..32) C++ SHARDS ==="
echo "JOB_ID=${SLURM_JOB_ID:-none} NODE=$(hostname) START_TIME=$(date -Is)"

"${PYTHON}" -u cluster/run_epyc9755_large_n_cpp.py --merge-shards

echo "END_TIME=$(date -Is)"
