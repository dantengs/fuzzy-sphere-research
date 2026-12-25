#!/bin/bash
#SBATCH -p normal
#SBATCH -N1
#SBATCH --ntasks=1
#SBATCH --hint=nomultithread
#SBATCH --output=logs/%x-%j.out
set -euo pipefail
umask 077
ulimit -c 0
cd "$SLURM_SUBMIT_DIR"
scontrol show job -o "$SLURM_JOB_ID" >"logs/$SLURM_JOB_ID.start"
base="$PWD/../parent"
source /work/example/dqcp_dmrg/venv_block2/bin/activate
export PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1
export PYTHONPATH="$base:$base/a11/v0.3.0:$base/a11/v0.3.0/tests"
export OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK" OMP_PLACES=cores OMP_PROC_BIND=close
export MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_DYNAMIC=FALSE MKL_DYNAMIC=FALSE OMP_WAIT_POLICY=PASSIVE
export TMPDIR="${SLURM_TMPDIR:-/tmp}"
sha256sum --quiet -c inputs.sha256
(cd "$base";sha256sum --quiet -c inputs.sha256)
out=trial-$SLURM_JOB_ID
mkdir "$out"
if [[ "$1" == 8 ]];then sha256sum --quiet -c passed.sha256;fi
if [[ "${2:-pilot}" == cold ]];then
    script=cold
    stages=(cold2 cold8 cold1 coldhalf)
elif [[ "${2:-pilot}" == wide || "${2:-pilot}" == tolerance ]];then
    stages=(direct relax pulse space medium)
    if [[ "$2" == tolerance ]];then stages=(loose mild);fi
    script=wide
    sha256sum --quiet -c pilot.sha256
else
    stages=(start base soft angular both noise raise)
    script=trial
fi
for variant in "${stages[@]}";do
    python -Bu "$base/timed.py" "$variant" "scripts/t_angular/$script.py" "$1" "$variant"
done
sha256sum --quiet -c inputs.sha256
sha256sum "$out"/*.json >"$out/derived.sha256"
