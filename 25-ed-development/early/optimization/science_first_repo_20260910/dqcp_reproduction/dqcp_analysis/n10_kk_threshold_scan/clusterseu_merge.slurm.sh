#!/usr/bin/env bash
#SBATCH --partition=small
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --mem=256M
#SBATCH --time=00:05:00
#SBATCH --exclude=example-node-384-4
#SBATCH --open-mode=append
#SBATCH --no-requeue

set -euo pipefail
umask 077
: "${DQCP_BASELINE_ROOT:?DQCP_BASELINE_ROOT is required}"
: "${DQCP_OUTPUT_ROOT:?DQCP_OUTPUT_ROOT is required}"

package_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)"
(cd "${package_dir}" && sha256sum -c PACKAGE.sha256)
test "$(hostname -s)" != "example-node-384-4"
test ! -e "${DQCP_OUTPUT_ROOT}/SUCCESS"
mkdir -p "${DQCP_OUTPUT_ROOT}/logs"

export PYTHONHASHSEED=0
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
export LC_ALL=C.UTF-8

python3 -B "${package_dir}/merge_validate.py" \
  --baseline-root="${DQCP_BASELINE_ROOT}" \
  --output-root="${DQCP_OUTPUT_ROOT}"
