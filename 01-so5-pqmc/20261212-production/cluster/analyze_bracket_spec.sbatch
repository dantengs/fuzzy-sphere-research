#!/bin/bash
#SBATCH --job-name=dqcp_bracket_analyze
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=bracket_analyze_%j_%x.out
#SBATCH --error=bracket_analyze_%j_%x.err
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 MPLBACKEND=Agg
cd "${PQMC_WORKDIR:-${SLURM_SUBMIT_DIR:?}}"
PYTHON="${PQMC_PYTHON:-/nfs/work/researcher/dqcp_dmrg/venv_block2/bin/python}"
# Never override --workers here: --workers is part of each task's sampling
# fingerprint and must match the production jobs verbatim.
if [[ -n "${SLURM_JOB_ID:-}" ]]; then
    {
echo "=== SLURM BRACKET ANALYSIS JOB ==="
echo "JOB_ID=${SLURM_JOB_ID:-none} NAME=${SLURM_JOB_NAME:-none} NODE=$(hostname) CPUS=${SLURM_CPUS_PER_TASK:-unset}"
echo "WORKDIR=$(pwd) START_TIME=$(date -Is)"
echo "ARGS=$*"
    } >&2
fi
"${PYTHON}" -u cluster/run_cpp_bracket_spectroscopy.py "$@"
if [[ -n "${SLURM_JOB_ID:-}" ]]; then echo "END_TIME=$(date -Is)" >&2; fi
