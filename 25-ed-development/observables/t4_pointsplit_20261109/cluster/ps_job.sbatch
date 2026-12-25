#!/bin/bash
# DRAFT — not submitted. Usage: sbatch --nodelist=<node> --cpus-per-task=<T> --mem=<M> ps_job.sbatch <N>
#SBATCH --job-name=ps_t4
#SBATCH --hint=nomultithread
#SBATCH --ntasks=1
#SBATCH --sockets-per-node=1
#SBATCH --output=/nfs/work/researcher/Tcc_pointsplit_20261109/logs/%x_%j.out
set -euo pipefail
R=/nfs/work/researcher/Tcc_pointsplit_20261109
source /nfs/work/researcher/Tcc_v0.0.1_20261011/env.sh
export OPENBLAS_NUM_THREADS=1
N=$1
echo "node $(hostname) cpus $SLURM_CPUS_PER_TASK mem ${SLURM_MEM_PER_NODE:-?} N=$N"; lscpu | grep -E "Socket|Core|Model name"
$JULIA --project=$TCC_PROJECT --threads=$SLURM_CPUS_PER_TASK $R/code/ps_run.jl $R/code/configs/ps_N$N.toml
