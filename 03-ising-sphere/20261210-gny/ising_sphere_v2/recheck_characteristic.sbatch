#!/usr/bin/env bash
#SBATCH --job-name=ising_fix_chk
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=256
#SBATCH --mem=300G
#SBATCH --time=00:45:00
#SBATCH --output=/nfs/work/researcher/DQCP_PQMC_20261209_ising_v2/results/recheck_bugfix_v2/slurm_%j.out
#SBATCH --error=/nfs/work/researcher/DQCP_PQMC_20261209_ising_v2/results/recheck_bugfix_v2/slurm_%j.err

set -euo pipefail

WORKDIR="/nfs/work/researcher/DQCP_PQMC_20261209_ising_v2"
PY="/nfs/work/researcher/dqcp_dmrg/venv_block2/bin/python"

cd "$WORKDIR"
mkdir -p results/recheck_bugfix_v2

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
export MALLOC_ARENA_MAX=2
export PYTHONPATH="$WORKDIR"

echo "Node: $(hostname), CPUs: ${SLURM_CPUS_PER_TASK:-256}, Start: $(date -Is)"
"$PY" -m unittest discover -s ising_sphere_v2/tests -v
"$PY" -m ising_sphere_v2.recheck_characteristic --cpus "${SLURM_CPUS_PER_TASK:-256}"
echo "Finished: $(date -Is)"
