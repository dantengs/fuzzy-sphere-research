#!/bin/bash
#SBATCH --partition=normal
#SBATCH --constraint=epyc9755
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=192
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --mem=80G
#SBATCH --time=04:00:00
#SBATCH --output=high_rank_cpp_%j_%x.out
#SBATCH --error=high_rank_cpp_%j_%x.err
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 MPLBACKEND=Agg
cd "${PQMC_WORKDIR:-${SLURM_SUBMIT_DIR:?}}"
if [[ -n "${PQMC_PYTHON:-}" ]]; then
    PYTHON="${PQMC_PYTHON}"
elif [[ -x /nfs/work/researcher/dqcp_dmrg/venv_block2/bin/python ]]; then
    PYTHON=/nfs/work/researcher/dqcp_dmrg/venv_block2/bin/python
else
    PYTHON=python3
fi
workers=${SLURM_CPUS_PER_TASK:-192}
echo "job=${SLURM_JOB_ID:-none} name=${SLURM_JOB_NAME:-none} host=$(hostname) workers=${workers} start=$(date -Is)"
"$PYTHON" -u cluster/run_cpp_high_rank_spectrum.py --workers "$workers" \
    --chains "${PQMC_CHAINS:-$workers}" "$@"
echo "end=$(date -Is)"
