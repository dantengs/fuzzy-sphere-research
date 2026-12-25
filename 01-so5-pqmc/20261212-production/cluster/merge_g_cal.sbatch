#!/bin/bash
#SBATCH --job-name=dqcp_g_cal_merge
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=02:00:00
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 MPLBACKEND=Agg
cd "${PQMC_WORKDIR:-${SLURM_SUBMIT_DIR:?}}"
PYTHON="${PQMC_PYTHON:-/nfs/work/researcher/dqcp_dmrg/venv_block2/bin/python}"
# All arguments (including both explicit ED references) are supplied by submitter.
# The runner writes the frozen PQMC fit before opening either reference.
"${PYTHON}" -u cluster/run_cpp_g_calibration.py --workers 192 --merge-shards \
    --reconcile-richardson --analyze-calibration "$@"
