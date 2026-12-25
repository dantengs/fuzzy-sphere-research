#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --mem=4G
#SBATCH --time=01:30:00
set -euo pipefail
root=${1:?isolated benchmark root}
release=${2:?source snapshot}
stage=${3:?stage}
mode=${4:-full}
cd "$root"
export PYTHONPATH="$root/$release"
export DQCP_V2_LAYER_LIB="$root/libdqcp_v2_layer.so"
export DQCP_V2_LAYER_BACKEND=cpp DQCP_V2_BRIDGE_QR=shared DQCP_V2_GREEN_QR=cached
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export NUMBA_CACHE_DIR="$root/jit/$SLURM_JOB_ID" PYTHONDONTWRITEBYTECODE=1
if [[ $release != frozen ]]; then
    export DQCP_V2_COMPUTE_LIB="$root/$release/libdqcp_v2_compute.so"
fi
py=${DQCP_V2_PYTHON:-/nfs/work/researcher/venv_dqcp_v2/bin/python}
cpu=$(awk '/Cpus_allowed_list:/{print $2}' /proc/self/status | cut -d, -f1 | cut -d- -f1)
if [[ $stage == tests ]]; then
    cd "$PYTHONPATH"
    export DQCP_V2_RUN_SLOW=1
    exec taskset -c "$cpu" "$py" -uB -m unittest discover -s dqcp_v2/tests -v
fi
idx=${SLURM_ARRAY_TASK_ID:-0}
sizes=(8 12)
options=()
if [[ $mode == short ]]; then options+=(--short); fi
driver="$root/$release/dqcp_v2/benchmark_compute.py"
if [[ $release == frozen ]]; then driver="$root/benchmark_compute.py"; fi
exec taskset -c "$cpu" "$py" -uB "$driver" --stage "$stage" \
    --n "${sizes[$((idx%2))]}" --replica "$((idx/2))" --out "$root/$mode" "${options[@]}"
