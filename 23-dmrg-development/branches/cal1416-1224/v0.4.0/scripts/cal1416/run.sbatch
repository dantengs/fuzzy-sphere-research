#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --hint=nomultithread
#SBATCH -p normal
#SBATCH --output=logs/%x-%j.out
set -euo pipefail
umask 077
ulimit -c 0
cd "$SLURM_SUBMIT_DIR"
point=$1
role=$2
test "$SLURMD_NODENAME" = "$3"
echo "$4  frozen.sha256" | sha256sum --quiet -c -
sha256sum --quiet -c frozen.sha256
sha256sum --quiet -c inputs.sha256
scontrol show job -o "$SLURM_JOB_ID" >"logs/$SLURM_JOB_ID.start"
source launch/env.sh
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK OMP_PLACES=threads OMP_PROC_BIND=close
export TMPDIR="$PWD/scratch/$SLURM_JOB_ID"
mkdir "$TMPDIR"
hostname
date -Iseconds
grep -E '^MemTotal:|^MemAvailable:' /proc/meminfo
python -B launch/check_scratch.py "$TMPDIR" --min-free-gib 200
function run_channel {
    local channel=$1
    local cmd=(probe/solve14.py "$point" "$channel")
    if [[ "$channel" = pair ]]; then
        cmd=(speed/extension/worker.py svdretry/svd_retry.py "$point" "$channel")
    fi
    python -Bu scripts/calibration/timed.py "$channel" pinned/pin.py "${cmd[@]}"
}
if [[ "$point" = qa6 && "$role" = check ]]; then
    python -Bu pinned/pin.py launch/check.py before
    for channel in current stress pair; do run_channel "$channel"; done
    python -Bu pinned/pin.py launch/check.py after
else
    test "$(cat logs/qa.pass)" = "$4"
    run_channel "$role"
fi
date -Iseconds
echo FINISHED "$SLURM_JOB_ID"
