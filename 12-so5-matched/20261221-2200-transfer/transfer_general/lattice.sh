#!/bin/bash
set -euo pipefail
cd /nfs/work/researcher/so5_n5_match_20261221
source p03/cluster/env.sh
run=$root/transfer_general/e1
task=$1
if [[ $task == cut ]]; then task=$SLURM_ARRAY_TASK_ID; fi
exec > "$run/logs/curve$task.log" 2>&1
date -u --iso-8601=seconds
hostname
for file in build_inputs verify_inputs curve_inputs; do sha256sum --quiet -c "$run/$file.sha256"; done
sha256sum --quiet -c p03.sha256
(cd "$run/src" && sha256sum --quiet -c ../build.lock)
(cd "$run/checks" && for n in 2 4 5; do sha256sum --quiet -c "$n.lock"; done)
case "$task" in
    half) ;;
    outer) (cd "$run/outer" && sha256sum --quiet -c half.lock);;
    compare)
        (cd "$run/cuts" && for j in {0..11}; do sha256sum --quiet -c "$j.lock"; done)
        (cd ed01/step && sha256sum --quiet -c merge.lock);;
    [0-9]|1[01]) (cd "$run/outer" && sha256sum --quiet -c outer.lock);;
    *) exit 2;;
esac
export PYTHONPATH="$root/p03"
export OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK" OMP_DYNAMIC=false OMP_PROC_BIND=close OMP_PLACES=cores
export TMPDIR="$run/tmp"
"$py" -B "$root/p08/cluster/timed.py" "$run/logs/curve$task.time" "$py" -B \
    "$run/src/lattice.py" "$run" "$task" "$SLURM_CPUS_PER_TASK" "$root/ed01/step/curve200.npz"
case "$task" in
    half|outer)
        (cd "$run/outer" && sha256sum [0-9]*/manifest > "$task.lock" && chmod a-w [0-9]*/manifest [0-9]*/state.npy "$task.lock");;
    compare)
        (cd "$run/match" && sha256sum curve200.npz flags.json > seal && chmod a-w curve200.npz flags.json seal);;
    *)
        (cd "$run/cuts" && sha256sum "$task.npz" > "$task.lock" && chmod a-w "$task.npz" "$task.lock");;
esac
date -u --iso-8601=seconds
touch "$run/logs/curve$task.complete"
