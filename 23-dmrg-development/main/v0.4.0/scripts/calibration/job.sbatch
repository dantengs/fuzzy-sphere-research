#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --hint=nomultithread
#SBATCH --time=7-00:00:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --open-mode=append
set -euo pipefail
umask 077
ulimit -c 0
cd "$SLURM_SUBMIT_DIR"
source /work/example/dqcp_dmrg/venv_block2/bin/activate
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1
export PYTHONPATH="$PWD:$PWD/a11/v0.4.0:$PWD/a11/v0.3.0:$PWD/a11/v0.3.0/tests:$PWD/batch"
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK OMP_PLACES=cores OMP_PROC_BIND=close
export MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_DYNAMIC=FALSE MKL_DYNAMIC=FALSE OMP_WAIT_POLICY=PASSIVE
export TMPDIR="${SLURM_TMPDIR:-/tmp}"
hostname
date -Iseconds
scontrol show job -o "$SLURM_JOB_ID" > "logs/$SLURM_JOB_ID.start"
grep -E '^Mem(Total|Free|Available)' /proc/meminfo
df -h "$TMPDIR"
sha256sum -c --quiet inputs.sha256
sha256sum inputs.sha256
point=$1
role=$2
mode=${3:-solve}
python -Bu cases.py "$point" "$role"
python -B -c 'import sys,importlib.metadata as m;print(sys.version,[(k,m.version(k)) for k in ["block2","scipy","numpy"]])'
if [[ "$role" == pair ]];then
    run=(pair.py "$point")
    if [[ "$point" == pilot ]];then gens=(8);else gens=(4 6);fi
else
    if [[ "$point" == pilot ]];then
        run=(run.py 6 "$role")
        gens=(3)
    else
        run=(run.py 10 "$role")
        gens=(3 4 5)
    fi
fi
next_stage() {
    local stage=$1
    local -a args=("${run[@]}" "$stage")
    if [[ "$point" != pilot && "$role" != pair ]];then args+=("$point");fi
    python -Bu timed.py "$stage" "${args[@]}"
}
case "$mode" in
    solve|resume) next_stage "$mode"; next_stage verify ;;
    verify) next_stage verify ;;
    measure) ;;
    *) exit 2 ;;
esac
for gen in "${gens[@]}";do
    python -Bu timed.py "read-$gen" measure.py "$point" "$role" "$gen"
done
date -Iseconds
echo "FINISHED $point $role"
