#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodelist=epyc7j13-256-0
#SBATCH --hint=nomultithread
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --output=logs/env-%j.out
set -euo pipefail
ulimit -c 0
umask 077
cd "$SLURM_SUBMIT_DIR"
source /work/example/dqcp_dmrg/venv_block2/bin/activate
export PYTHONPATH="$PWD/v0.4.0:$PWD/v0.4.0/tests:$PWD/v0.4.0/tools:$PWD/v0.3.0:$PWD/v0.3.0/tests"
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export OMP_PROC_BIND=close OMP_PLACES=cores OMP_DYNAMIC=FALSE MKL_DYNAMIC=FALSE OMP_WAIT_POLICY=PASSIVE
export TMPDIR="${SLURM_TMPDIR:-/tmp}"
date -Is
hostname
scontrol show job -o "$SLURM_JOB_ID" > "logs/$SLURM_JOB_ID.start"
sha256sum -c --quiet inputs.sha256
sha256sum inputs.sha256
case "$1" in
  profile)
      command -v g++ || true
      export PYTHONPATH="$PYTHONPATH:$PWD/v0.4.0/scripts/calibration_speed:$PWD/v0.4.0/scripts/coupling_n6"
      python -Bu v0.4.0/tools/env_profile/pair.py "${@:2}"
      ;;
  check) python -Bu v0.4.0/tools/env_reuse/check.py "$2" ;;
  compare) python -Bu v0.4.0/tools/env_reuse/bench.py "${@:2}" ;;
  replay)
      sha256sum -c --quiet public.sha256
      python -Bu v0.4.0/tools/env_reuse/roundtrip.py "${@:2}"
      sha256sum -c --quiet public.sha256
      ;;
  *) exit 2 ;;
esac
date -Is
echo "FINISHED $*"
