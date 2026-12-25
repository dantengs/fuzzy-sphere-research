#!/bin/bash
#SBATCH --partition=normal
#SBATCH --constraint=epyc9755
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=256
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --mem=240G
#SBATCH --time=12:00:00
#SBATCH --output=bracket_spec_%j_%x.out
#SBATCH --error=bracket_spec_%j_%x.err
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 MPLBACKEND=Agg
cd "${PQMC_WORKDIR:-${SLURM_SUBMIT_DIR:?}}"
PYTHON="${PQMC_PYTHON:-/nfs/work/researcher/dqcp_dmrg/venv_block2/bin/python}"
# Preserve explicit plan workers (part of the sampling fingerprint). Supply the
# allocation-sized default only when the caller has not specified workers.
worker_args=(--workers "${SLURM_CPUS_PER_TASK:-256}")
for arg in "$@"; do
    case "$arg" in --workers|--workers=*) worker_args=(); break ;; esac
done
if [[ -n "${SLURM_JOB_ID:-}" ]]; then
    {
        echo "=== SLURM BRACKET SPECTROSCOPY JOB ==="
        echo "JOB_ID=${SLURM_JOB_ID} NAME=${SLURM_JOB_NAME:-none} NODE=$(hostname) CPUS=${SLURM_CPUS_PER_TASK:-unset}"
        echo "WORKDIR=$(pwd) START_TIME=$(date -Is)"
        echo "ARGS=${worker_args[*]} $*"
    } >&2
fi
"${PYTHON}" -u cluster/run_cpp_bracket_spectroscopy.py "${worker_args[@]}" "$@"
if [[ -n "${SLURM_JOB_ID:-}" ]]; then
    echo "END_TIME=$(date -Is)" >&2
fi
