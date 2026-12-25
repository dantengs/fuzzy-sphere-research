#!/bin/bash
set -euo pipefail
cd /nfs/work/researcher/so5_n5_match_20261221
source p03/cluster/env.sh
run=$root/routeA/s1
ed=$root/routeA/e1
exec >"$run/logs/$1.log" 2>&1
date -u --iso-8601=seconds
hostname
for file in "$run/sources.sha256" routeA/f2/archive.sha256 routeA/f1/sources.sha256 p03.sha256; do
    sha256sum --quiet -c "$file"
done
export PYTHONPATH="$root/routeA/f1/src:$root/core"
run_py() {
    "$py" -B "$root/p08/cluster/timed.py" "$run/logs/$1.time" "$py" -B "$run/src/$1.py" "${@:2}"
}
case "$1" in
    table)
        (cd routeA/f1/rows && for i in {0..63}; do sha256sum --quiet -c "$i.lock"; done)
        run_py tabulate "$root/routeA/f1/rows" "$run/table"
        (cd "$run/table" && sha256sum index.csv table.npz > seal && chmod a-w index.csv table.npz seal)
        ;;
    estimate)
        (cd "$run/table" && sha256sum --quiet -c seal)
        run_py precision "$run/table/table.npz" "$run/est"
        (cd "$run/est" && sha256sum replicas.npz windows.json > seal && chmod a-w replicas.npz windows.json seal)
        ;;
    compare)
        (cd "$run/est" && sha256sum --quiet -c seal)
        (cd "$ed/pred" && sha256sum --quiet -c seal)
        (cd "$ed/exact" && sha256sum --quiet -c merge.lock)
        run_py matched "$run/est" "$ed" "$run/comparison"
        (cd "$run/comparison" && sha256sum raw.csv matched.json > seal && chmod a-w raw.csv matched.json seal)
        ;;
    *) exit 2;;
esac
touch "$run/logs/$1.complete"
date -u --iso-8601=seconds
