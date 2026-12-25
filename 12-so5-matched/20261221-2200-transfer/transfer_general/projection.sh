#!/bin/bash
# Only for individually reviewed physical runs. No submission or automatic retries.
set -euo pipefail
cd /nfs/work/researcher/so5_n5_match_20261221
source p03/cluster/env.sh
base=$root/transfer_general
run=$base/n8v1
job=$1
case "$job" in
    outer|group[0-4]) test "$SLURM_CPUS_PER_TASK" = 256;;
    merge) test "$SLURM_CPUS_PER_TASK" = 1;;
    *) exit 2;;
esac
test "$SLURM_JOB_NUM_NODES" = 1
case "$(hostname -s)" in example-node-384-[0-4]) ;; *) exit 2;; esac
exec 9>"$run/locks/$job.writer"
flock -n 9
hostname
date -u --iso-8601=seconds
sha256sum --quiet -c "$run/inputs.sha256"
sha256sum --quiet -c "$base/e1/build_inputs.sha256"
sha256sum --quiet -c "$base/e1/curve_inputs.sha256"
(cd "$base/e1/src" && sha256sum --quiet -c ../build.lock)
for folder in "$base/e1/match" "$base/pilot1"; do (cd "$folder" && sha256sum --quiet -c seal); done
jq -e '.passed==true' "$base/pilot1/results.json" > /dev/null
jq -e '.passed==true' "$base/e1/match/flags.json" > /dev/null
export PYTHONPATH="$base/e1/src:$root/p03"
export OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK" OMP_DYNAMIC=false OMP_PLACES=cores OMP_PROC_BIND=spread
export TMPDIR="$run/tmp"
step() {
    srun --nodes=1 --ntasks=1 --cpus-per-task="$SLURM_CPUS_PER_TASK" --cpu-bind=cores \
        "$py" -B "$root/p08/cluster/timed.py" "$run/logs/$SLURM_JOB_ID-$1.time" \
        "$py" -B "$run/src/projection.py" "$run" "$1" "$SLURM_CPUS_PER_TASK" "$SLURM_JOB_ID"
}
case "$job" in
    outer)
        test ! -e "$run/outer/outer.lock"
        step outer
        (cd "$run/outer"
         sha256sum {10..80..10}/manifest {89..100}/manifest > "../attempts/$SLURM_JOB_ID-outer.lock"
         ln "../attempts/$SLURM_JOB_ID-outer.lock" outer.lock
         chmod a-w [0-9]*/state.npy [0-9]*/manifest outer.lock)
        ;;
    group*)
        (cd "$run/outer" && sha256sum --quiet -c outer.lock)
        case "$job" in
            group0) cuts=(11 2 0);;
            group1) cuts=(10 3);;
            group2) cuts=(9 4);;
            group3) cuts=(8 5);;
            group4) cuts=(7 6 1);;
        esac
        for j in "${cuts[@]}"; do
            if [[ -f "$run/cuts/$j.lock" ]]; then
                (cd "$run/cuts" && sha256sum --quiet -c "$j.lock")
                continue
            fi
            test ! -e "$run/cuts/$j.npz"
            step "$j"
            (cd "$run/cuts"
             sha256sum "$j.npz" > "../attempts/$SLURM_JOB_ID-$j.lock"
             ln "../attempts/$SLURM_JOB_ID-$j.lock" "$j.lock"
             chmod a-w "$j.lock")
        done
        ;;
    merge)
        test ! -e "$run/match"
        (cd "$run/cuts" && for j in {0..11}; do sha256sum --quiet -c "$j.lock"; done)
        step merge
        (cd "$run/match" && sha256sum --quiet -c seal && sha256sum seal)
        ;;
esac
date -u --iso-8601=seconds
touch "$run/logs/$SLURM_JOB_ID-$job.complete"
