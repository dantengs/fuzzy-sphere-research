#!/bin/bash
#SBATCH -p normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --hint=nomultithread
#SBATCH --time=7-00:00:00
#SBATCH --output=logs/%x-%j.out
set -euo pipefail
umask 077
ulimit -c 0
cd "$SLURM_SUBMIT_DIR"
n=$1
action=$2
shift 2
case "$n" in
    6) app="$PWD/lo" ;;
    10) app="$PWD" ;;
    *) exit 2 ;;
esac
source /work/example/dqcp_dmrg/venv_block2/bin/activate
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1
export PYTHONPATH="$PWD:$app:$app/a11/v0.4.0:$app/a11/v0.3.0:$app/a11/v0.3.0/tests:$app/batch"
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK OMP_PLACES=cores OMP_PROC_BIND=close
export MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_DYNAMIC=FALSE MKL_DYNAMIC=FALSE OMP_WAIT_POLICY=PASSIVE
export TMPDIR="${SLURM_TMPDIR:-/tmp}"
hostname
date -Iseconds
scontrol show job -o "$SLURM_JOB_ID" > "logs/$SLURM_JOB_ID.start"
(cd "$app";sha256sum --quiet -c inputs.sha256)
sha256sum -c --quiet analysis.sha256
case "$action" in
    predict|confirm) python -Bu "$app/timed.py" "$action" match.py "$n" "$action" ;;
    overlap|compare|ed6) python -Bu "$app/timed.py" "$action" "$action.py" "$n" "$@" ;;
    *) exit 2 ;;
esac
echo "DONE $n $action"
date -Iseconds
