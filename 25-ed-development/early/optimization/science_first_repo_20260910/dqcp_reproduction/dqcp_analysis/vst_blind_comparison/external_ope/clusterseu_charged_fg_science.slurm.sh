#!/usr/bin/env bash
# Direct scientific charged-sector calculation for one N and one F/V endpoint.
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --threads-per-core=1
#SBATCH --hint=nomultithread
#SBATCH --mem=64G
#SBATCH --time=04:00:00
#SBATCH --open-mode=append
#SBATCH --no-requeue

set -euo pipefail

: "${DQCP_CONTROL_ROOT:?}"
: "${DQCP_TASK_MANIFEST:?}"
: "${DQCP_OUTPUT_ROOT:?}"
: "${DQCP_RUNTIME_PROJECT_ROOT:?}"
: "${DQCP_SOURCE_ROOT:?}"

test ! -e "$DQCP_OUTPUT_ROOT"
mkdir -p "$(dirname "$DQCP_OUTPUT_ROOT")"

source /etc/profile.d/modules.sh
module purge
module use /cluster/releases/current/modulefiles/Core
module load julia/1.11.7

export JULIA_NUM_THREADS="$SLURM_CPUS_PER_TASK"
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export DQCP_SOURCE_ROOT

echo "N=$(basename "$DQCP_TASK_MANIFEST") node=$(hostname) julia=$(julia --version) threads=$JULIA_NUM_THREADS"

exec julia --startup-file=no --compiled-modules=no \
  --project="$DQCP_RUNTIME_PROJECT_ROOT" \
  "$DQCP_CONTROL_ROOT/charged_fg_minimal_worker.jl" \
  --manifest "$DQCP_TASK_MANIFEST" \
  --outdir "$DQCP_OUTPUT_ROOT"
