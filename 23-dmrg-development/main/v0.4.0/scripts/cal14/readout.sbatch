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
export PYTHONPATH="$PWD/readout:$PWD:$PWD/scripts/cal14:$PWD/scripts/fastg:$PWD/scripts/physics_jt:$PWD/scripts/calibration:$PWD/scripts/coupling_n6:$PWD/a11/v0.3.0:$PWD/a11/v0.3.0/tests:$PWD/batch"
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK OMP_PLACES=cores OMP_PROC_BIND=close
export MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_DYNAMIC=FALSE MKL_DYNAMIC=FALSE OMP_WAIT_POLICY=PASSIVE
export TMPDIR="${SLURM_TMPDIR:-/tmp}"
hostname
date -Iseconds
sha256sum -c --quiet inputs.sha256
sha256sum --quiet -c "$phase/locked.sha256"
sha256sum --quiet -c readout.sha256
sha256sum --quiet -c pilot2.sha256
if [[ "$phase" != edge6 ]];then sha256sum --quiet -c edge6.sha256; fi
test "$role" == pair
python -Bu scripts/calibration/timed.py solve readout/solve14.py "$phase" "$role"
date -Iseconds
