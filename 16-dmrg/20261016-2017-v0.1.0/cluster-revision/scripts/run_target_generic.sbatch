#!/bin/bash
# Generic one-target job; resources come from the sbatch command line (see submit_six.sh).
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --time=2-00:00:00
#SBATCH -o logs/%x-%j.out
#SBATCH -e logs/%x-%j.err
set -euo pipefail
CONFIG=$1
TARGET=$2
ROOT=${SLURM_SUBMIT_DIR:-$(pwd)}
cd "$ROOT"
source "${FSDMRG_VENV:-$ROOT/../venv_block2}/bin/activate"
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8}
export MKL_NUM_THREADS=1
export OMP_PROC_BIND=close OMP_PLACES=cores
echo "host=$(hostname) cpus=$OMP_NUM_THREADS start=$(date -Is) config=$CONFIG target=$TARGET"
TIMECMD=(); [ -x /usr/bin/time ] && TIMECMD=(/usr/bin/time -v)
"${TIMECMD[@]}" python -u -m fsdmrg.run "$CONFIG" "$TARGET"
RC=$?
# Final MPS is exported to <out>/<target>/mps_final; drop node-local scratch unless asked to keep it.
if [ "${FSDMRG_KEEP_SCRATCH:-0}" != 1 ]; then
  SCR=$(python -c "import sys
try:
 import tomllib
except ModuleNotFoundError:
 import tomli as tomllib
c=tomllib.load(open('$CONFIG','rb')); print(c['scratch_root'])")
  case "$SCR" in /tmp/*) [ -f "$(python -c "import sys
try:
 import tomllib
except ModuleNotFoundError:
 import tomli as tomllib
c=tomllib.load(open('$CONFIG','rb')); print(c['out'])")/$TARGET/mps_final/${TARGET}_final-mps_info.bin" ] && rm -rf "$SCR/$TARGET";; esac
fi
echo "end=$(date -Is)"
