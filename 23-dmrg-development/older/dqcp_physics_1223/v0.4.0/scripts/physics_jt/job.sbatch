#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodelist=epyc7j13-256-1
#SBATCH --hint=nomultithread
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --time=7-00:00:00
#SBATCH --output=logs/%x-%j.out
set -euo pipefail
umask 077
ulimit -c 0
cd "$SLURM_SUBMIT_DIR"
source /work/example/dqcp_dmrg/venv_block2/bin/activate
export PYTHONPATH="$PWD/v0.3.0:$PWD/v0.4.0/scripts:$PWD/v0.3.0/tests"
export PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export OMP_PLACES=cores OMP_PROC_BIND=close OMP_WAIT_POLICY=PASSIVE MKL_DYNAMIC=FALSE OMP_DYNAMIC=FALSE
export TMPDIR="${SLURM_TMPDIR:-/tmp}"
sha256sum --quiet -c inputs.sha256
sha256sum inputs.sha256
hostname
date -Iseconds
scontrol show job -o "$SLURM_JOB_ID" > "logs/$SLURM_JOB_ID.start"
grep -E '^Mem(Free|Available)' /proc/meminfo
python -B -c 'import importlib.metadata as m, sys; print(sys.version, [(p,m.version(p)) for p in ["block2","numpy","scipy"]])'
base=v0.4.0/scripts/physics_jt
if (( $# == 0 )); then
    python -B "$base/timed.py" floor.time.json "$base/floor.py"
fi
for run in "$@"; do
    [[ $run =~ ^[[:alnum:]-]+$ ]] || exit 1
    for mode in solve verify; do
        python -B "$base/timed.py" "$run.$mode.time.json" "$base/state.py" "$run" "$mode" > "logs/$run.$mode.out"
        tail -n 1 "logs/$run.$mode.out"
    done
done
date -Iseconds
echo "PHYSICS_DONE"
