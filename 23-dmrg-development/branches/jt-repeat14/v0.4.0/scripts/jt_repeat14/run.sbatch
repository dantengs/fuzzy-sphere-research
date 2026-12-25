#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --hint=nomultithread
#SBATCH --cpus-per-task=32
#SBATCH --output=logs/repeat-%j.out
set -euo pipefail
umask 077
ulimit -c 0
cd "$SLURM_SUBMIT_DIR"
job="$SLURM_JOB_ID"
scontrol show job -o "$job" >"logs/$job.start"
test "$SLURM_CPUS_PER_TASK" -eq 32
session="$1"
case "$session" in
    six) order=(ja jb tb ta); node=example-node-384-2; mem=12 ;;
    j) order=(ja jb); node=example-node-384-2; mem=224 ;;
    t) order=(tb ta); node=example-node-384-3; mem=224 ;;
    *) exit 2 ;;
esac
test "$SLURM_JOB_NODELIST" = "$node"
test "$SLURM_MEM_PER_NODE" -eq "$((mem * 1024))"
grep -E '^(MemAvailable|MemFree|Cached|MemTotal):' /proc/meminfo | tee logs/memory.txt
test "$(awk '/MemAvailable:/ {print $2}' logs/memory.txt)" -gt "$((mem * 1024 * 1024))"
df -Pk . | tee logs/storage.txt
test "$(awk 'END {print $4}' logs/storage.txt)" -gt 209715200
source /work/example/dqcp_dmrg/venv_block2/bin/activate
unset PYTHONPATH
export PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1
export OMP_NUM_THREADS=32 OMP_PLACES=cores OMP_PROC_BIND=close OMP_DYNAMIC=FALSE
export MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_DYNAMIC=FALSE OMP_WAIT_POLICY=PASSIVE
mkdir runs scratch
export TMPDIR="$PWD/scratch"
base="$PWD/v0.4.0/scripts"
here="$base/jt_repeat14"
cat revision.json
sha256sum --quiet -c staged.sha256
for tag in "${order[@]}";do
    python -Bu "$base/calibration/timed.py" "$tag" "$base/cal14/pin.py" \
        "$here/solve.py" "$session" "$tag"
    test -s "runs/$tag/result.json"
    sha256sum --quiet -c staged.sha256
done
echo "FINISHED $job"
