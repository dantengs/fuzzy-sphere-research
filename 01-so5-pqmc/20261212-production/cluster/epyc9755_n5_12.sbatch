#!/bin/bash
#SBATCH --job-name=dqcp_n5_12_deep
#SBATCH --partition=normal
#SBATCH --nodelist=example-node-384-0
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=256
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --mem=96G
#SBATCH --time=06:00:00
#SBATCH --output=/nfs/work/researcher/DQCP_PQMC_20261202/results/n5_12_projection_scaled/slurm_%j.out
#SBATCH --error=/nfs/work/researcher/DQCP_PQMC_20261202/results/n5_12_projection_scaled/slurm_%j.err

set -euo pipefail

export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
export PQMC_WORKERS=256
export PQMC_BRIDGE_WEIGHT=0.25
export MPLBACKEND=Agg

WORKDIR=/nfs/work/researcher/DQCP_PQMC_20261202
PYTHON=/nfs/work/researcher/dqcp_dmrg/venv_block2/bin/python

mkdir -p "${WORKDIR}/results/n5_12_projection_scaled"
cd "${WORKDIR}"

echo "=== SLURM JOB METADATA ==="
echo "JOB_ID=${SLURM_JOB_ID:-none}"
echo "NODELIST=${SLURM_JOB_NODELIST:-$(hostname)}"
echo "CPUS_PER_TASK=${SLURM_CPUS_PER_TASK:-256}"
echo "START_TIME=$(date -Is)"
lscpu | grep -E "Model name|Socket|Core\(s\) per socket|Thread\(s\) per core|CPU\(s\):" || true
free -h || true

if [ -x /usr/bin/time ]; then
    /usr/bin/time -v "${PYTHON}" -u cluster/run_n5_12_ed_benchmark.py
else
    time "${PYTHON}" -u cluster/run_n5_12_ed_benchmark.py
fi

echo "=== POST-PROCESSING N=5..12 COMPARISON VS ED ==="
"${PYTHON}" -u scripts/compare_n5_12_ed.py --data-dir results/n5_12_projection_scaled --no-fail-empty || true

echo "END_TIME=$(date -Is)"
