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
phase=$1
role=$2
scontrol show job -o "$SLURM_JOB_ID" >"logs/$SLURM_JOB_ID.start"
source /work/example/dqcp_dmrg/venv_block2/bin/activate
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1
export PYTHONPATH="$PWD/relax:$PWD:$PWD/scripts/cal14:$PWD/scripts/fastg:$PWD/scripts/physics_jt:$PWD/scripts/calibration:$PWD/scripts/coupling_n6:$PWD/a11/v0.3.0:$PWD/a11/v0.3.0/tests:$PWD/batch"
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK OMP_PLACES=cores OMP_PROC_BIND=close
export MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_DYNAMIC=FALSE MKL_DYNAMIC=FALSE OMP_WAIT_POLICY=PASSIVE
export TMPDIR="${SLURM_TMPDIR:-/tmp}"
hostname
date -Iseconds
sha256sum -c --quiet inputs.sha256
sha256sum --quiet -c "$phase/locked.sha256"
sha256sum --quiet -c relax.sha256
sha256sum --quiet -c pilot.sha256
case "$phase" in prep6|back6) ;; *) sha256sum --quiet -c relax6.sha256 ;; esac
if [[ "$role" == stress ]]; then
    python -Bu scripts/calibration/timed.py solve relax/relax.py "$phase"
elif [[ "$role" == check && "$phase" == back6 ]]; then
    python -Bu scripts/calibration/timed.py check relax/verify6.py
else
    exit 1
fi
date -Iseconds
