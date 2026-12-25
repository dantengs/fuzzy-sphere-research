#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --time=12:00:00
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 MPLBACKEND=Agg
WORKDIR="${PQMC_WORKDIR:?PQMC_WORKDIR must be set}"
cd "${WORKDIR}"
if [[ -d "${WORKDIR}/cpp_cpu/runtime_libs" ]]; then
    export LD_LIBRARY_PATH="${WORKDIR}/cpp_cpu/runtime_libs:${LD_LIBRARY_PATH:-}"
fi
PYTHON="${PQMC_PYTHON:-/nfs/work/researcher/dqcp_dmrg/venv_block2/bin/python}"
{
    echo "=== SLURM HETERO FSS JOB ==="
    echo "JOB_ID=${SLURM_JOB_ID:-none} NAME=${SLURM_JOB_NAME:-none} NODE=$(hostname) CPUS=${SLURM_CPUS_PER_TASK:-unset}"
    echo "WORKDIR=${WORKDIR} START_TIME=$(date -Is)"
    echo "ARGS=$*"
} >&2
"${PYTHON}" -u cluster/run_cpp_fss_calibration.py "$@"
echo "END_TIME=$(date -Is)" >&2
