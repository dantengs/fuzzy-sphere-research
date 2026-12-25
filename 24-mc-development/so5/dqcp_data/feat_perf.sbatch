#!/bin/bash
set -euo pipefail
cd "$1"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export PYTHONPATH="$PWD/featC-release/src"
(cd featC-release && sha256sum --quiet -c freeze.sha256)
(cd review2-release && sha256sum --quiet -c freeze.sha256)
(cd feat-variants && sha256sum --quiet -c checksums)
cd "$1"
/scratch/researcher/venv_dqcp_v2/bin/python -B performance.py "$PWD/data/feat-perf-$SLURM_ARRAY_TASK_ID" \
  "$PWD/runtime/libscipy_openblas64_-99b71e71.so" "$PWD/feat-variants/cpu-0-0" "$PWD/feat-variants/cpu-1-0" \
  "$PWD/feat-variants/cpu-1-1" "$PWD/featC-release/build/dqcp_cpu" --n "$SLURM_ARRAY_TASK_ID" \
  --previous "$PWD/review2-release" --repeats 3
