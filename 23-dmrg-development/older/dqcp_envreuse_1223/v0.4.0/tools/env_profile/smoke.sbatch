#!/bin/bash
#SBATCH --partition=normal
#SBATCH --hint=nomultithread
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=3G
#SBATCH --output=logs/env-%j.out
set -euo pipefail
umask 077
ulimit -c 0
cd "$SLURM_SUBMIT_DIR"
source /work/example/dqcp_dmrg/venv_block2/bin/activate
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK OMP_PROC_BIND=close OMP_PLACES=cores
export MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_DYNAMIC=FALSE MKL_DYNAMIC=FALSE OMP_WAIT_POLICY=PASSIVE
ext="$PWD/../package-01/extension"
export DQCP_ENV_MANIFEST_SHA256=e47f6834726968355852053fbcecc3494485d43e5b07c572b0f72f945738b5ac
scontrol show job -o "$SLURM_JOB_ID" >"logs/$SLURM_JOB_ID.start"
sha256sum -c --quiet inputs.sha256
sha256sum inputs.sha256
script=v0.4.0/tools/env_profile/smoke.py
for source in s14 s12; do
    export PYTHONPATH="$PWD/$source/v0.4.0:$PWD/v0.4.0/tools:$PWD/v0.4.0/scripts/calibration_speed:$PWD/v0.4.0/scripts/coupling_n6:$PWD/v0.3.0:$PWD/v0.3.0/tests"
    export DQCP_ENV_MIB=32
    if [[ "$source" == s12 ]]; then export DQCP_ENV_MIB=96; fi
    python -Bu "$ext/worker.py" "$script" "$source" pair
done
# A bad extension identifier and an unrelated role must each stop before loading the solver.
if DQCP_ENV_MANIFEST_SHA256=bad python -Bu "$ext/worker.py" "$script" s12 pair 2>"logs/$SLURM_JOB_ID.pin"; then exit 3; fi
grep -F 'extension identity differs' "logs/$SLURM_JOB_ID.pin"
if python -Bu "$ext/worker.py" "$script" s14 current 2>"logs/$SLURM_JOB_ID.role"; then exit 4; fi
grep -F 'ValueError: usage: worker.py' "logs/$SLURM_JOB_ID.role"
sha256sum -c --quiet inputs.sha256
echo FINISHED smoke
