#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodelist=example-node-384-0
#SBATCH --hint=nomultithread
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --time=7-00:00:00
#SBATCH --output=logs/%x-%j.out
set -euo pipefail
umask 077
ulimit -c 0
cd "$SLURM_SUBMIT_DIR"
test "$(hostname -s)" = example-node-384-0
test "$SLURM_CPUS_PER_TASK" -le 64
test "$SLURM_MEM_PER_NODE" -le 90112
scontrol show job -o "$SLURM_JOB_ID" > logs/"$SLURM_JOB_ID".start
src="$1"
shift
export RUN_ROOT="$PWD/runs/$SLURM_JOB_ID" TMPDIR="$PWD/runs/$SLURM_JOB_ID/tmp"
mkdir "$RUN_ROOT" "$TMPDIR"
export J_SOURCE="$PWD/$src.sha256"
sha256sum --quiet -c "$J_SOURCE"
sha256sum "$J_SOURCE"
date -Is
grep -E 'MemTotal|MemAvailable' /proc/meminfo
source /work/example/dqcp_dmrg/venv_block2/bin/activate
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1
export PYTHONPATH="$PWD/$src/v0.3.0:$PWD/$src/v0.4.0:$PWD/$src/v0.4.0/tools:$PWD/native"
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK OMP_PLACES=threads OMP_PROC_BIND=close
export OMP_DYNAMIC=FALSE OMP_WAIT_POLICY=PASSIVE MKL_DYNAMIC=FALSE MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
f="$src/v0.4.0/scripts/spin5_j/bench.py"
if [ "$1" = terminal ];then
    python -Bu native/pin.py "$src/v0.4.0/scripts/spin5_j/terminal.py"
elif [ "$1" = replay ];then
    python -Bu native/pin.py "$f" "$@"
else
    python -Bu native/pin.py "$f" solve "$@"
    python -Bu native/pin.py "$f" verify "$@"
fi
date -Is
echo "DONE $SLURM_JOB_ID"
