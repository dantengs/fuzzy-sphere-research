#!/usr/bin/env bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --mem=4G
#SBATCH --time=04:00:00
set -euo pipefail

root=${1:?isolated benchmark directory}
stage=${2:?baseline, layer, bridge, greens, compare, or test}
mode=${3:-full}
py=${DQCP_V2_PYTHON:-/nfs/work/researcher/venv_dqcp_v2/bin/python}
index=${SLURM_ARRAY_TASK_ID:-0}
sizes=(8 12)
n=${sizes[$((index % 2))]}
replica=$((index / 2))
work=$(mktemp -d "${TMPDIR:-/tmp}/dqcp_v2_${SLURM_JOB_ID}.XXXXXXXX")
trap 'rm -rf -- "$work"' EXIT
export NUMBA_CACHE_DIR="$work/numba" OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export NUMBA_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export PYTHONPATH="$root/candidate"
if [[ $stage == baseline ]]; then
    export PYTHONPATH="$root/reference"
elif [[ $stage == layer ]]; then
    # Frozen Python code with only propagator.py and native/ replaced.
    export PYTHONPATH="$root/layer-only"
fi
if [[ $stage != baseline && $stage != compare && -z ${DQCP_V2_LAYER_LIB:-} ]]; then
    export DQCP_V2_LAYER_LIB="$work/libdqcp_v2_layer.so"
    g++ --version | head -1
    g++ -std=c++17 -O3 -march=native -ffp-contract=off -fPIC -shared \
        "$PYTHONPATH/dqcp_v2/native/quadrature.cpp" -o "$DQCP_V2_LAYER_LIB"
fi
cd "$PYTHONPATH"
if [[ $stage == test ]]; then
    export DQCP_V2_RUN_SLOW=1
    "$py" -B -m unittest discover -s dqcp_v2/tests -v
else
    options=()
    if [[ $mode == short ]]; then options+=(--short); fi
    # The single-task batch step already owns its CPU. Launching an extra
    # srun step can exhaust Slurm's per-node reserved step ports.
    "$py" -B "$root/benchmark_native_chain.py" \
        --stage "$stage" --n "$n" --replica "$replica" --out "$root/$mode" "${options[@]}"
fi
