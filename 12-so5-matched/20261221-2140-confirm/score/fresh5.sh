#!/bin/bash
# No scheduler calls. One phase per manually released allocation.
# Arguments: phase, code SHA, written release SHA, input SHA, part or aggregate SHA.
set -euo pipefail
cd /nfs/work/researcher/so5_n5_match_20261221
source p03/cluster/env.sh
phase=$1
out="$root/score/fresh01"
[[ "$SLURM_JOB_PARTITION" == normal && "$SLURM_JOB_NUM_NODES" == 1 ]]
if [[ $phase == run ]]; then
    part=$5
    [[ $part =~ ^[0-4]$ && $SLURM_JOB_NODELIST == example-node-384-$part ]]
    [[ $SLURM_CPUS_PER_TASK -ge $((13 - (part == 4))) ]]
else
    [[ $SLURM_JOB_NODELIST == example-node-384-2 ]]
fi
lock() {
    printf '%s  %s\n' "$1" "$2" | sha256sum --quiet -c -
}
code() {
    lock "$1" score/fresh5.lock
    lock "$2" score/go5.json
    for f in score/fresh5.lock score/fresh.lock p03.sha256 p04.sha256 p05.sha256 p06.sha256; do
        sha256sum --quiet -c "$f"
    done
    (cd routeE && sha256sum --quiet -c protocol.sha256)
}
code "$2" "$3"
export PYTHONPATH="$root/core"
timed() {
    prefix=$1
    shift
    "$py" -B score/rss.py "$out/$prefix" "$py" -B "$@" >"$out/$prefix.log" 2>&1
}
finish() {
    dest=$1
    shift
    sha256sum "$@" > "$dest"
    chmod 400 "$@" "$dest"
    sha256sum --quiet -c "$dest"
    sha256sum "$dest"
}
if [[ $phase != prepare ]]; then
    test -f "$out/prepare.complete"
    (cd "$out" && lock "$4" input.lock && sha256sum --quiet -c input.lock)
    cmp -s score/go5.json "$out/release.json"
fi
if [[ $phase == predict || $phase == raw ]]; then
    test -f "$out/aggregate.complete"
    (cd "$out/aggregate" && lock "$5" seal && sha256sum --quiet -c seal)
fi
case "$phase" in
    prepare)
        for r in E F; do
            test -f "score/sealed-old-$r/complete"
            (cd "score/sealed-old-$r" && sha256sum --quiet -c seal)
        done
        (cd pq01 && sha256sum --quiet -c input.lock)
        mkdir -m 700 "$out" "$out/chains"
        cp score/go5.json "$out/release.json"
        timed decision score/flow.py prepare
        timed prepare p04/mc/tasks.py prepare "$out" "$out/plan.json"
        timed inputs score/flow.py inputs
        (cd "$out" && finish input.lock release.json decision.json plan.json tables.npz inputs.json inputs.review.json)
        ;;
    run)
        mkdir "$out/run-once-$part"
        timed "run$part" p04/mc/tasks.py run "$out" "$root/solver" "$blas" "$part" 5
        (cd "$out" && finish "run$part.lock" "part$part.json" "run$part.log" "run$part.rss.csv" "run$part.time.json")
        phase="run$part"
        ;;
    aggregate)
        for i in {0..4}; do
            test -f "$out/run$i.complete"
            (cd "$out" && sha256sum --quiet -c "run$i.lock")
        done
        mkdir "$out/aggregate"
        timed check score/flow.py check
        timed aggregate p05/mc/aggregate.py "$out" "$out/plan.json" "$out/aggregate" "$root/solver" "$blas"
        (cd "$out/aggregate" && finish seal *.npz meta.json blind/mc.npz ../input.lock ../run?.lock ../chains.review.json)
        ;;
    predict)
        mkdir "$out/pred-E"
        export PYTHONPATH="$root/routeE"
        timed predict score/flow.py predict
        (cd "$out/pred-E" && finish seal mc.json receipt.json ../aggregate/seal ../decision.json)
        ;;
    raw)
        mkdir "$out/raw"
        (cd ed01/continuum && sha256sum --quiet -c seal)
        (cd ed01/step && sha256sum --quiet -c merge.lock)
        export PYTHONPATH="$root/p06/compare:$root/core"
        timed raw score/flow.py raw
        (cd "$out/raw" && finish seal elements.csv quality.json review.json ../aggregate/seal)
        ;;
    *) exit 2 ;;
esac
code "$2" "$3"
touch "$out/$phase.complete"
