#!/bin/bash
#SBATCH --job-name=dqcp_pqmc_epyc
#SBATCH --partition=normal
#SBATCH --nodelist=example-node-384-0
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=256
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --mem=360G
#SBATCH --time=04:00:00
#SBATCH --output=/nfs/work/researcher/DQCP_PQMC_20261130/results/cluster_epyc9755/slurm_%j.out
#SBATCH --error=/nfs/work/researcher/DQCP_PQMC_20261130/results/cluster_epyc9755/slurm_%j.err

set -euo pipefail

export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
export PQMC_WORKERS=256

WORKDIR=/nfs/work/researcher/DQCP_PQMC_20261130
PYTHON=/nfs/work/researcher/dqcp_dmrg/venv_block2/bin/python

mkdir -p "${WORKDIR}/results/cluster_epyc9755"
cd "${WORKDIR}"

echo "=== SLURM JOB METADATA ==="
echo "JOB_ID=${SLURM_JOB_ID:-none}"
echo "NODELIST=${SLURM_JOB_NODELIST:-$(hostname)}"
echo "CPUS_PER_TASK=${SLURM_CPUS_PER_TASK:-256}"
echo "START_TIME=$(date -Is)"
lscpu | grep -E "Model name|Socket|Core\(s\) per socket|Thread\(s\) per core|CPU\(s\):" || true
free -h || true

if [ -x /usr/bin/time ]; then
    /usr/bin/time -v "${PYTHON}" -u cluster/run_epyc9755_campaign.py
else
    time "${PYTHON}" -u cluster/run_epyc9755_campaign.py
fi

echo "END_TIME=$(date -Is)"
