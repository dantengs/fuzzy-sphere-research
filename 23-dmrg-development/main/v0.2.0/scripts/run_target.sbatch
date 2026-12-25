#!/bin/bash
# One target state per job on a whole EPYC9755 node (256 physical cores).
#   sbatch scripts/run_target.sbatch configs/N16_epyc9755.toml vacuum
# S must start after vacuum has finished (use --dependency=afterok:<vacuum job>).
# Fill PARTITION / NODELIST to match the cluster (same nodes as the Tcc N11 jobs).
#SBATCH -J fsdmrg
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=256
#SBATCH --hint=nomultithread
#SBATCH --exclusive
#SBATCH --mem=350G
#SBATCH --time=7-00:00:00
#SBATCH -o logs/fsdmrg-%j.out
#SBATCH -e logs/fsdmrg-%j.err
##SBATCH -p PARTITION
##SBATCH --nodelist=example-node-384-1

set -euo pipefail
CONFIG=$1
TARGET=$2
ROOT=${FSDMRG_ROOT:-$(cd "$(dirname "$0")/.." && pwd)}
source "${FSDMRG_VENV:-$ROOT/../venv_block2}/bin/activate"
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-256}
export MKL_NUM_THREADS=1
export OMP_PROC_BIND=spread OMP_PLACES=cores
cd "$ROOT"
echo "host=$(hostname) start=$(date -Is) config=$CONFIG target=$TARGET"
python -c "import block2, numpy; print('block2', block2.__file__, 'numpy', numpy.__version__)"
TIMECMD=(); [ -x /usr/bin/time ] && TIMECMD=(/usr/bin/time -v)
"${TIMECMD[@]}" python -u -m fsdmrg.run "$CONFIG" "$TARGET"
echo "end=$(date -Is)"
