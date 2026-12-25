#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --mem=4G
#SBATCH --time=00:20:00
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1
export NUMBA_CACHE_DIR="$PWD/jit/$SLURM_JOB_ID" PYTHONDONTWRITEBYTECODE=1
cd distribution
export PYTHONPATH="$PWD" DQCP_V2_RUN_SLOW=1
unset DQCP_V2_LAYER_LIB DQCP_V2_COMPUTE_LIB DQCP_V2_LAYER_BACKEND DQCP_V2_MEASUREMENT_BACKEND DQCP_V2_SAMPLER_BACKEND
py=/nfs/work/researcher/venv_dqcp_v2/bin/python
"$py" -uB -c 'from dqcp_v2.native import runtime; from dqcp_v2.propagator import QuadratureStrang2; modes=(QuadratureStrang2(8,1.,.04).backend,runtime.resolve_sampler(),runtime.resolve_measurement());print(modes);assert modes==("cpp","cpp","cpp")'
export DQCP_V2_LAYER_LIB="$PWD/dqcp_v2/native/libdqcp_v2_layer.so"
exec "$py" -uB -m unittest discover -s dqcp_v2/tests -v
