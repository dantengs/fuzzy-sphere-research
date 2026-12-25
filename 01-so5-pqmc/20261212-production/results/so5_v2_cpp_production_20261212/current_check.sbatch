#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --mem=4G
#SBATCH --time=00:15:00
set -euo pipefail
export PYTHONPATH="$PWD/release"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1
export NUMBA_CACHE_DIR="$PWD/jit/$SLURM_JOB_ID" PYTHONDONTWRITEBYTECODE=1
py=/nfs/work/researcher/venv_dqcp_v2/bin/python
sizes=(8 12)
n=${sizes[$SLURM_ARRAY_TASK_ID]}
args=(--point "N${n}_g1.0" --arm main --chains 2 --workers 1 --warmup 3 --block-length 3 --measure-every 2)
export DQCP_V2_LAYER_LIB="$PWD/libdqcp_v2_layer.so"
unset DQCP_V2_COMPUTE_LIB DQCP_V2_SAMPLER_BACKEND DQCP_V2_MEASUREMENT_BACKEND
for mode in numba python auto cpp; do
    opts=(--layer-backend cpp)
    if [[ $mode == numba ]]; then opts=(--layer-backend numba); fi
    if [[ $mode == auto || $mode == cpp ]]; then
        export DQCP_V2_COMPUTE_LIB="$PWD/release/libdqcp_v2_compute.so"
    fi
    if [[ $mode == cpp ]]; then
        opts+=(--sampler-backend cpp --measurement-backend cpp)
    fi
    "$py" -uB -m dqcp_v2.current_campaign "${args[@]}" "${opts[@]}" --out-dir "$PWD/current/$mode"
done
# Request the completed manifest once more. The two checkpoint files should be reused.
"$py" -uB -m dqcp_v2.current_campaign "${args[@]}" "${opts[@]}" --out-dir "$PWD/current/cpp"
