#!/usr/bin/env bash
# This script never submits or changes a Slurm allocation.
set -euo pipefail
: "${SLURM_JOB_ID:?run within a Slurm allocation}"
: "${SLURM_NNODES:?missing allocated node count}"
: "${XNODE_ROOT:?set absolute source root}"
: "${XNODE_THREADS:?set physical cores per rank matching allocation}"
source /etc/profile.d/modules.sh
module use /cluster/addons/ib-base-20261014/modulefiles
module load mpi/ib-base-20261014
module load julia/1.11.7
ranks=$((2 * SLURM_NNODES))
: "${SLURM_NTASKS:?allocation must explicitly reserve two tasks per node}"
: "${SLURM_CPUS_PER_TASK:?allocation must explicitly reserve CPUs per task}"
[[ "${SLURM_NTASKS_PER_NODE:-}" == 2 ]] || { echo 'require --ntasks-per-node=2' >&2; exit 1; }
[[ "$SLURM_NTASKS" -eq "$ranks" ]] || { echo 'allocation task count differs from two ranks per node' >&2; exit 1; }
[[ "$XNODE_THREADS" =~ ^[1-9][0-9]*$ && "$XNODE_THREADS" -le "$SLURM_CPUS_PER_TASK" ]] || { echo 'rank threads exceed allocated CPUs' >&2; exit 1; }
# Allocation must reserve >=2*XNODE_THREADS cores per node and enough RAM.
# map by socket, not by a guessed NUMA domain; binding is reported for review.
exec mpirun -np "$ranks" --map-by "ppr:1:socket:PE=$XNODE_THREADS" \
  --bind-to core --report-bindings --mca pml ucx \
  bash "$XNODE_ROOT/bin/rank_entry.sh"
