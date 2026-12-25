#!/bin/bash
#SBATCH -p normal
#SBATCH -N1
#SBATCH --ntasks=1
#SBATCH --hint=nomultithread
#SBATCH --nodelist=example-node-384-0
#SBATCH --output=logs/%x-%j.out
set -euo pipefail
umask 077
ulimit -c 0
cd "$SLURM_SUBMIT_DIR"
scontrol show job -o "$SLURM_JOB_ID" >"logs/$SLURM_JOB_ID.start"
base="$PWD/../parent"
source /work/example/dqcp_dmrg/venv_block2/bin/activate
export PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1
export PYTHONPATH="$PWD:$base/a11/v0.3.0:$base/a11/v0.3.0/tests:$base/batch:$base"
export OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK" OMP_PLACES=cores OMP_PROC_BIND=close
export MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_DYNAMIC=FALSE MKL_DYNAMIC=FALSE OMP_WAIT_POLICY=PASSIVE
export TMPDIR="${SLURM_TMPDIR:-/tmp}"
sha256sum --quiet -c inputs.sha256
(cd "$base";sha256sum --quiet -c inputs.sha256)
out=trial-$SLURM_JOB_ID
mkdir "$out"
if [[ "$1" != 6 ]];then sha256sum --quiet -c passed-"$1".sha256;fi
if [[ "$2" == tensor ]];then
    python -Bu "$base/timed.py" tensor scripts/cal14/pin.py tests/test_spin5_single.py
    cp "logs/$SLURM_JOB_ID-tensor.json" "$out/test.json"
elif [[ "$2" == check ]];then
    (cd "../$3";grep -q 'JobState=COMPLETED' "logs/$4.final";sha256sum --quiet -c "trial-$4/derived.sha256")
    python -Bu "$base/timed.py" check scripts/cal14/pin.py scripts/spin5_t/recheck.py "$@"
else
    python -Bu "$base/timed.py" solve scripts/cal14/pin.py scripts/spin5_t/run.py "$@"
fi
sha256sum --quiet -c inputs.sha256
sha256sum "$out"/*.json >"$out/derived.sha256"
