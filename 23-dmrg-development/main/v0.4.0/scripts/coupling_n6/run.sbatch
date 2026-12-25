#!/bin/bash
#SBATCH -p normal
#SBATCH --hint=nomultithread
#SBATCH -N1
#SBATCH -n1
#SBATCH -c2
#SBATCH --mem=4G
#SBATCH --time=7-00:00:00
#SBATCH --output=logs/%x-%A-%a.out
set -euo pipefail
umask 077
ulimit -c 0
cd "$SLURM_SUBMIT_DIR"
source /work/example/dqcp_dmrg/venv_block2/bin/activate
export PYTHONPATH="$PWD" PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export OMP_PLACES=cores OMP_PROC_BIND=close OMP_WAIT_POLICY=PASSIVE MKL_DYNAMIC=FALSE OMP_DYNAMIC=FALSE
export TMPDIR="${SLURM_TMPDIR:-/tmp}"
sha256sum --quiet -c inputs.sha256
hostname
date -Iseconds
scontrol show job -o "$SLURM_JOB_ID" > "logs/$SLURM_JOB_ID.start"
case "$1" in
    left|right|confirm)
        if [[ "$1" = confirm ]]; then sha256sum --quiet -c proposals.sha256; fi
        python -Bu states.py "$1" "$SLURM_ARRAY_TASK_ID" solve
        python -Bu states.py "$1" "$SLURM_ARRAY_TASK_ID" verify ;;
    project|predict|score)
        sha256sum --quiet -c "$1.sha256"
        python -Bu "$1.py" "${SLURM_ARRAY_TASK_ID:-0}" ;;
    *) exit 2 ;;
esac
date -Iseconds
echo "DONE $1"
