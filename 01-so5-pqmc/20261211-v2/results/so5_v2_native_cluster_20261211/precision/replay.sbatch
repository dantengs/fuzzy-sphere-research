#!/usr/bin/env bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --hint=nomultithread
#SBATCH --nodelist=epyc7j13-256-1
#SBATCH --time=00:30:00
#SBATCH --job-name=dqcp_dd_replay
set -euo pipefail
root=${1:?benchmark root}
out="$root/precision"
candidate="$root/candidate"
runner=${3:-"$root/precision/replay.py"}
stages=(baseline layer bridge greens)
if [[ ${2:-} == release ]]; then
    out="$root/precision/release"
    candidate="$root/release/candidate"
    stages=(bridge greens)
    mkdir -p "$out"
    cp "$root/precision/"{field.npy,input.json,baseline.npz,baseline.json,layer.npz,layer.json} "$out/"
fi
py=/nfs/work/researcher/venv_dqcp_v2/bin/python
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 DQCP_V2_LAYER_LIB="$root/build/libdqcp_v2_layer.so"
cache=$(mktemp -d "${TMPDIR:-/tmp}/dqcp_dd_${SLURM_JOB_ID}.XXXXXXXX")
trap 'rm -rf -- "$cache"' EXIT
export NUMBA_CACHE_DIR="$cache"
cd "$out"
taskset -pc $$
for stage in "${stages[@]}"; do
    case $stage in
      baseline) src="$root/reference"; layer=numba; bridge=reference; green=reference ;;
      layer) src="$root/layer-only"; layer=cpp; bridge=reference; green=reference ;;
      bridge) src="$candidate"; layer=cpp; bridge=shared; green=reference ;;
      greens) src="$candidate"; layer=cpp; bridge=shared; green=cached ;;
    esac
    export PYTHONPATH="$src" DQCP_V2_LAYER_BACKEND="$layer"
    export DQCP_V2_BRIDGE_QR="$bridge" DQCP_V2_GREEN_QR="$green"
    "$py" -B "$runner" "$stage" --output "$out"
done
"$py" -B "$runner" compare --output "$out"
