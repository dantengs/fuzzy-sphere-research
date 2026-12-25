#!/bin/bash
#SBATCH --job-name=ising_v2_pqmc
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=256
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --mem=360G
#SBATCH --time=02:00:00

set -euo pipefail

export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1

WORKDIR="${ISING_WORKDIR:-/nfs/work/researcher/DQCP_PQMC_20261209_ising_v2}"
OUT_DIR="${ISING_OUT_DIR:-${WORKDIR}/results/cluster_epyc9755}"
PYTHON="${ISING_PYTHON:-/nfs/work/researcher/dqcp_dmrg/venv_block2/bin/python}"
SHARD_ID="${SHARD_ID:-0}"
NUM_SHARDS="${NUM_SHARDS:-3}"

cd "${WORKDIR}"
mkdir -p "${OUT_DIR}/logs" "${OUT_DIR}/tasks"

echo "=== ISING SPHERE V2 CLUSTER SHARD ${SHARD_ID}/${NUM_SHARDS} ==="
echo "JOB_ID=${SLURM_JOB_ID:-none}"
echo "NODELIST=${SLURM_JOB_NODELIST:-$(hostname)}"
echo "START_TIME=$(date -Is)"

"${PYTHON}" -u -B -m ising_sphere_v2.cluster_campaign \
    --out-dir "${OUT_DIR}" \
    --shard-id "${SHARD_ID}" \
    --num-shards "${NUM_SHARDS}" \
    --node-cores 256 \
    --chains-per-task 64

echo "END_TIME=$(date -Is)"
