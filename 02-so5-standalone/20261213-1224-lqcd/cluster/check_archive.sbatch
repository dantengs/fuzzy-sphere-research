#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --mem=4G
#SBATCH --time=00:10:00
set -euo pipefail
cd "$1"
sha256sum -c freeze.sha256 --quiet
export PYTHONPATH="$PWD/src" PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
py=${DQCP_PYTHON:-python3}
trap 'rc=$?; echo "exit=$rc utc=$(date -u -Is)"' EXIT
if [[ "$2" = compact ]]; then
    "$py" -B -m frontend.compact "$3" "$4"
elif [[ "$2" = select ]]; then
    "$py" -B -m tests.freeze_case "$3" "$4"
elif [[ "$2" = verify ]]; then
    "$py" -B -m tests.legacy "$3" "$4" "$5"
elif [[ "$2" = spot ]]; then
    shift 2
    out=$1
    blas=$2
    shift 2
    "$py" -B -m tests.spot "$out" build/dqcp_cpu_spot "$blas" "$@"
else
    exit 2
fi
