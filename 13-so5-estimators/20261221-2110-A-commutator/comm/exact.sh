#!/bin/bash
set -euo pipefail
cd /nfs/work/researcher/so5_n5_match_20261221
source p03/cluster/env.sh
run=$root/routeA/e1
src=$run/src
out=$run/exact
job=$1
if [[ $job == k ]]; then job=k$SLURM_ARRAY_TASK_ID; fi
exec >"$run/logs/$job.log" 2>&1
date -u --iso-8601=seconds
hostname
sha256sum --quiet -c "$run/sources.sha256"
for f in p03.sha256 p08.sha256; do sha256sum --quiet -c "$f"; done
export PYTHONPATH="$root/p03:$root/core"
timer() {
    "$py" -B "$root/p08/cluster/timed.py" "$run/logs/$1.time" "$py" -B "${@:2}"
}
calculate() {
    timer "$1" "$src/commutator.py" "$root" "$out" "$1"
}
if [[ $job != tiny ]]; then (cd "$out" && sha256sum --quiet -c tiny.lock); fi
case "$job" in
    tiny)
        calculate tiny
        (cd "$out" && sha256sum tiny.json > tiny.lock)
        ;;
    a|b|outer|k[0-9]|k1[0-9]|merge)
        if [[ $job == k* ]]; then (cd "$out" && sha256sum --quiet -c outer.lock); fi
        if [[ $job == merge ]]; then
            (cd "$out" && for k in outer k{0..19}; do sha256sum --quiet -c "$k.lock"; done)
        fi
        calculate "$job"
        file=$job
        if [[ $job == merge ]];then file=c;fi
        (cd "$out" && sha256sum "$file.npz" > "$job.lock")
        ;;
    predict)
        (cd "$out" && for k in a b merge; do sha256sum --quiet -c "$k.lock"; done)
        (cd ed01/pred && sha256sum --quiet -c seal)
        (cd ed01/step && sha256sum --quiet -c merge.lock)
        (cd ed01/continuum && sha256sum --quiet -c seal)
        calculate stage
        unset PYTHONPATH
        cd "$run/pred"
        timer predict "$root/p08/blind2/predict.py"
        sha256sum a.npz b.npz c.npz a.json b.json c.json > seal
        chmod a-w a.npz b.npz c.npz a.json b.json c.json seal
        ;;
    gate)
        (cd "$run/pred" && sha256sum --quiet -c seal)
        (cd ed01/continuum && sha256sum --quiet -c seal)
        timer gate "$root/p03/compare/ed_gate.py" "$root/p03/plan.json" "$root/ed01" "$run/pred" "$run/gate.json"
        ;;
    *) exit 2;;
esac
touch "$run/logs/$job.complete"
date -u --iso-8601=seconds
