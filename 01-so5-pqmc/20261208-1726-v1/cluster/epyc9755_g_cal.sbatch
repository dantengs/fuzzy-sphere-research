#!/bin/bash
#SBATCH --partition=normal
#SBATCH --constraint=epyc9755
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=192
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --mem=80G
#SBATCH --time=12:00:00
#SBATCH --output=g_cal_%j_%x.out
#SBATCH --error=g_cal_%j_%x.err
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 MPLBACKEND=Agg
cd "${PQMC_WORKDIR:-${SLURM_SUBMIT_DIR:?}}"
PYTHON="${PQMC_PYTHON:-/nfs/work/researcher/dqcp_dmrg/venv_block2/bin/python}"
"${PYTHON}" -u cluster/run_cpp_g_calibration.py --workers "${SLURM_CPUS_PER_TASK:-192}" "$@"
