#!/usr/bin/env bash
#SBATCH --job-name=fuzzy3d_ising
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=256
#SBATCH --mem=300G
#SBATCH --time=01:00:00
#SBATCH --output=/nfs/work/researcher/DQCP_PQMC_20261209_ising_v2/fuzzy_ising_3d_v2/results/slurm_%j.out
#SBATCH --error=/nfs/work/researcher/DQCP_PQMC_20261209_ising_v2/fuzzy_ising_3d_v2/results/slurm_%j.err

set -euo pipefail

WORKDIR="/nfs/work/researcher/DQCP_PQMC_20261209_ising_v2"
PY="/nfs/work/researcher/dqcp_dmrg/venv_block2/bin/python"

cd "$WORKDIR"
mkdir -p fuzzy_ising_3d_v2/results

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
export MALLOC_ARENA_MAX=2
export PYTHONPATH="$WORKDIR"

echo "Node: $(hostname), CPUs: ${SLURM_CPUS_PER_TASK:-256}, Start: $(date -Is)"
"$PY" -m fuzzy_ising_3d_v2.cluster_campaign \
  --workers "${SLURM_CPUS_PER_TASK:-256}" \
  --output "$WORKDIR/fuzzy_ising_3d_v2/results/cluster_fuzzy_3d_ising_report.json" \
  --seed 20261209
echo "Done: $(date -Is)"
