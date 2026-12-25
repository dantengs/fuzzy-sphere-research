#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodelist=example-node-384-0
#SBATCH --hint=nomultithread
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --output=logs/env-%j.out
set -euo pipefail
umask 077
ulimit -c 0
cd "$SLURM_SUBMIT_DIR"
source /work/example/dqcp_dmrg/venv_block2/bin/activate
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1
export PYTHONPATH="$PWD/v0.4.0:$PWD/v0.4.0/tools:$PWD/v0.3.0:$PWD/v0.3.0/tests"
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK OMP_PROC_BIND=close OMP_PLACES=cores
export MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_DYNAMIC=FALSE MKL_DYNAMIC=FALSE OMP_WAIT_POLICY=PASSIVE
scontrol show job -o "$SLURM_JOB_ID" >"logs/$SLURM_JOB_ID.start"
sha256sum -c --quiet inputs.sha256
sha256sum inputs.sha256
test ! -f v0.3.0/fsdmrg/ed.py
date -Is
program=trial.py
if [[ "${1:-}" == identity ]]; then
    program=identity.py
fi
python -Bu v0.4.0/scripts/cal14/pin.py "v0.4.0/tools/split_roots/$program" "$@"
date -Is
echo "FINISHED $*"
