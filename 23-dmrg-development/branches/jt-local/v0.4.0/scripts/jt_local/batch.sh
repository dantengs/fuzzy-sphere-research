#!/usr/bin/env bash
#SBATCH --partition=normal
#SBATCH --nodelist=example-node-384-0
#SBATCH --hint=nomultithread
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --output=logs/%x-%j.out
set -euo pipefail
umask 077
ulimit -c 0
n=$1
case "$n-$SLURM_CPUS_PER_TASK-$SLURM_MEM_PER_NODE" in
    6-4-8192|8-8-24576) ;;
    *) echo "Unexpected allocation"; exit 2;;
esac
job=$SLURM_JOB_ID
scontrol show job -o "$job" > "logs/$job.start"
sha256sum --quiet -c inputs.sha256
source /work/example/dqcp_dmrg/venv_block2/bin/activate
mkdir "runs/$job"
export TMPDIR="$PWD/runs/$job"
export PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1
export PYTHONPATH="$PWD/qa/n6:$PWD/v0.3.0:$PWD/v0.4.0/scripts/coupling_n6"
export OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK" OMP_PLACES=cores OMP_PROC_BIND=close
export OMP_DYNAMIC=FALSE MKL_DYNAMIC=FALSE OMP_WAIT_POLICY=PASSIVE MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python -Bu -c 'import sys,importlib.metadata as m; print(sys.version,[(k,m.version(k)) for k in ("block2","numpy","scipy")]); assert m.version("block2")=="0.5.4"'
worker() {
    local stage="$1-$2"
    echo "START $job $stage"
    python -Bu v0.4.0/scripts/calibration/timed.py "$stage" pin.py \
        v0.4.0/scripts/jt_local/trial.py "$n" "$1" "$2" > "logs/$job-$stage.out" 2>&1
    echo "END $job $stage"
}
worker current parent
worker current strict
worker current early
worker stress parent
worker stress early
worker stress strict
for role in current stress; do
    parent="runs/$job/$role/generation_00000001"
    test "$(sha256sum "$parent/manifest.json" | cut -d' ' -f1)" = "$(cat "$parent/COMPLETE")"
done
echo "DONE $job N=$n"
