#!/bin/bash
#SBATCH --partition=normal
#SBATCH --constraint=epyc9755
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=256
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --mem=96G
#SBATCH --time=04:00:00
#SBATCH --output=/nfs/work/researcher/DQCP_PQMC_20261202/results/n5_12_projection_scaled/logs/slurm_%j_%x.out
#SBATCH --error=/nfs/work/researcher/DQCP_PQMC_20261202/results/n5_12_projection_scaled/logs/slurm_%j_%x.err

set -euo pipefail

export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
export PQMC_WORKERS="${SLURM_CPUS_PER_TASK:-256}"
export PQMC_BRIDGE_WEIGHT=0.25
export MPLBACKEND=Agg

WORKDIR=/nfs/work/researcher/DQCP_PQMC_20261202
PYTHON=/nfs/work/researcher/dqcp_dmrg/venv_block2/bin/python

mkdir -p "${WORKDIR}/results/n5_12_projection_scaled/logs" "${WORKDIR}/results/n5_12_projection_scaled/shards"
cd "${WORKDIR}"

echo "=== SLURM SHARD JOB METADATA ==="
echo "JOB_ID=${SLURM_JOB_ID:-none} NAME=${SLURM_JOB_NAME:-none} NODE=$(hostname)"
echo "ARGS=$*"
echo "START_TIME=$(date -Is)"

"${PYTHON}" -u cluster/run_n5_12_ed_benchmark.py "$@"

echo "END_TIME=$(date -Is)"
