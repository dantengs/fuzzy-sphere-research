#!/usr/bin/env bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --time=16:00:00

set -euo pipefail

WORKDIR="${DQCP_V2_WORKDIR:-/nfs/work/researcher/DQCP_PQMC_20261211_so5_v2}"
OUT_DIR="${DQCP_V2_OUT_DIR:-${WORKDIR}/campaigns/stage1_ed_closure_20261211}"
PY="${DQCP_V2_PYTHON:-/nfs/work/researcher/venv_dqcp_v2/bin/python}"
POINT_ID="${DQCP_V2_POINT_ID:?DQCP_V2_POINT_ID must be set}"
WORKERS="${DQCP_V2_WORKERS:-${SLURM_CPUS_PER_TASK:-128}}"

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
export MALLOC_ARENA_MAX=2
export PYTHONPATH="${WORKDIR}"
export NUMBA_CACHE_DIR="/tmp/numba_dqcp_v2_${USER}_${SLURM_JOB_ID:-local}"

mkdir -p "${NUMBA_CACHE_DIR}" "${OUT_DIR}"
trap 'rm -rf "${NUMBA_CACHE_DIR}"' EXIT

cd "${WORKDIR}"
echo "[$(date -Is)] Host=$(hostname) Job=${SLURM_JOB_ID:-none} Point=${POINT_ID} Workers=${WORKERS} NumbaCache=${NUMBA_CACHE_DIR}"

# 1. Single-process Numba JIT pre-compilation into node-local /tmp (avoids 256-worker NFS cache race)
"${PY}" -u -B -m dqcp_v2.cluster_stage1_campaign --mode warmup-jit

# 2. Execute 4-arm matched PQMC point (main + init_zeros + theta_deep + dt_half) with atomic batch checkpoints
"${PY}" -u -B -m dqcp_v2.cluster_stage1_campaign \
  --mode run-point \
  --point-id "${POINT_ID}" \
  --out-dir "${OUT_DIR}" \
  --processes "${WORKERS}"

echo "[$(date -Is)] Completed Point=${POINT_ID}"
