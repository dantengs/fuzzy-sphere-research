#!/bin/bash
# No automatic submissions. Each N8 stage requires independent release.
set -euo pipefail
cd /nfs/work/researcher/so5_n5_match_20261221
source p03/cluster/env.sh
base=$root/transfer_general
n=$1
job=$2
case "$n" in
    5) run=$base/e2; old=$base/e1; threads=2;;
    8) run=$base/n8v2; old=$base/n8v1; threads=256;;
    *) exit 2;;
esac
if [[ $job == merge ]]; then threads=1; fi
test "$SLURM_CPUS_PER_TASK" = "$threads"
test "$SLURM_JOB_NUM_NODES" = 1
case "$(hostname -s)" in example-node-384-[0-4]) ;; *) exit 2;; esac
hostname
date -u --iso-8601=seconds
sha256sum --quiet -c "$run/inputs.sha256"
sha256sum --quiet -c "$base/e2/source.sha256"
sha256sum --quiet -c "$base/e1/build_inputs.sha256"
sha256sum --quiet -c "$base/e1/curve_inputs.sha256"
(cd "$base/e1/src" && sha256sum --quiet -c ../build.lock)
(cd "$old/outer" && sha256sum --quiet -c outer.lock)
if [[ $n == 8 ]]; then
    sha256sum --quiet -c "$base/n8v1/inputs.sha256"
    (cd "$base/e2/match" && sha256sum --quiet -c seal)
    jq -e '.passed==true' "$base/e2/match/flags.json" >/dev/null
fi
export PYTHONPATH="$base/e2/src:$base/e1/src:$root/p03:$base/n8v1/src"
export OMP_NUM_THREADS="$threads" OMP_DYNAMIC=false OMP_PLACES=cores OMP_PROC_BIND=spread
export TMPDIR="$run/tmp"
step() {
    srun --nodes=1 --ntasks=1 --cpus-per-task="$threads" --cpu-bind=cores \
        "$py" -B "$root/p08/cluster/timed.py" "$run/logs/$SLURM_JOB_ID-$1.time" \
        "$py" -B "$base/e2/src/corrected.py" "$base" "$n" "$1" "$threads" "$SLURM_JOB_ID"
}
verify_cut() {
    (cd "$run/cuts" && sha256sum --quiet -c "$1.lock")
    jq -e '.finite and .identity and .psd' "$run/cuts/$1.json" >/dev/null
}
case "$n-$job" in
    5-cut) cuts=("$SLURM_ARRAY_TASK_ID");;
    8-zero) cuts=(0);;
    8-seven) verify_cut 0; cuts=(7);;
    8-group[0-4])
        verify_cut 0
        verify_cut 7
        case "$job" in
            group0) cuts=(11 1);;
            group1) cuts=(10 2);;
            group2) cuts=(9 3);;
            group3) cuts=(8 4);;
            group4) cuts=(6 5);;
        esac;;
    5-merge|8-merge)
        for j in {0..11}; do verify_cut "$j"; done
        if [[ $n == 5 ]]; then (cd ed01/step && sha256sum --quiet -c merge.lock); fi
        step merge
        if [[ $n == 5 ]]; then
            (cd "$run/match" && sha256sum curve200.npz flags.json > seal && chmod a-w curve200.npz flags.json seal)
        fi
        (cd "$run/match" && sha256sum --quiet -c seal && sha256sum seal)
        cuts=();;
    *) exit 2;;
esac
for j in "${cuts[@]}"; do
    exec 9>"$run/locks/$j.writer"
    flock -n 9
    test ! -e "$run/cuts/$j.lock"
    step "$j"
    (cd "$run/cuts"
     sha256sum "$j.npz" "$j.json" > "../attempts/$SLURM_JOB_ID-$j.lock"
     ln "../attempts/$SLURM_JOB_ID-$j.lock" "$j.lock"
     chmod a-w "$j.lock")
    verify_cut "$j"
    exec 9>&-
done
date -u --iso-8601=seconds
touch "$run/logs/$SLURM_JOB_ID-$job.complete"
