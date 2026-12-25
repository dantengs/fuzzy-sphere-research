#!/bin/bash
#SBATCH -p normal
#SBATCH -N1
#SBATCH --ntasks=1
#SBATCH --hint=nomultithread
#SBATCH --output=logs/%x-%j.out
set -euo pipefail
umask 077
cd "$SLURM_SUBMIT_DIR"
scontrol show job -o "$SLURM_JOB_ID" >"logs/$SLURM_JOB_ID.start"
source /work/example/dqcp_dmrg/venv_block2/bin/activate
export PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1
export PYTHONPATH="$PWD:$PWD/parent/a11/v0.4.0:$PWD/parent/a11/v0.3.0:$PWD/parent/a11/v0.3.0/tests:$PWD/parent/batch"
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK OMP_PLACES=cores OMP_PROC_BIND=close
export MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_DYNAMIC=FALSE MKL_DYNAMIC=FALSE OMP_WAIT_POLICY=PASSIVE
sha256sum --quiet -c inputs.sha256
(cd ../fastg-02; sha256sum --quiet -c receipts.sha256)
(cd parent; sha256sum --quiet -c inputs.sha256)
if [[ "$1" == 10 ]];then sha256sum --quiet -c passed.sha256;fi
python -Bu parent/timed.py read replay.py "$@"
