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
export OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK" OMP_PLACES=cores OMP_PROC_BIND=close
export MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_DYNAMIC=FALSE MKL_DYNAMIC=FALSE OMP_WAIT_POLICY=PASSIVE
export TMPDIR="${SLURM_TMPDIR:-/tmp}"
test "$SLURM_CPUS_PER_TASK" -eq 32
sha256sum --quiet -c inputs.sha256
(cd "$base";sha256sum --quiet -c inputs.sha256)
sha256sum --quiet -c passed-10.sha256

# Reuse each original archive verbatim. A fresh Python interpreter and
# separate files for every worker avoid shared Python and solver caches.
function matched_worker() (
    cd "$1"
    export PYTHONPATH="$PWD:$base/a11/v0.3.0:$base/a11/v0.3.0/tests:$base/batch:$base"
    out=trial-$SLURM_JOB_ID
    mkdir "$out"
    cp "../logs/$SLURM_JOB_ID.start" logs/
    sha256sum --quiet -c inputs.sha256
    echo "start $(date -Is) $*"
    printf '%s %s %s 10 %s %s %s ' "$(date -Is)" "$SLURM_JOB_ID" "$SLURM_JOB_NAME" \
        "$1" "$((SLURM_MEM_PER_NODE/1024))" "$SLURM_CPUS_PER_TASK" >submissions
    echo "${*:2}" >>submissions
    python -Bu "$base/timed.py" solve scripts/cal14/pin.py scripts/spin5_t/run.py 10 "$@" \
        >"logs/$SLURM_JOB_NAME-$SLURM_JOB_ID.out" 2>&1
    sha256sum --quiet -c inputs.sha256
    sha256sum "$out"/*.json >"$out/derived.sha256"
    echo "finish $(date -Is) $*"
)
matched_worker ab 1000 1000 2000 4000 6000 6000
matched_worker spin 1800 2200 2200 --extra 1536 --center after-cold
sha256sum --quiet -c inputs.sha256
