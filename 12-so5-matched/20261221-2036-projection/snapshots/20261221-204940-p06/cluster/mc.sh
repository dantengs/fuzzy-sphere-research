#!/bin/bash
source "$1/cluster/env.sh"
pkg="$1"; action="$2"
sha256sum -c --quiet p03.sha256
sha256sum -c --quiet p04.sha256
out="$root/pq01"
export PYTHONPATH="$root/core"
case "$action" in
    prepare)
        grep -q '"passed": true' ed01/gate.json
        mkdir "$out" "$out/chains"
        "$py" -B "$pkg/mc/tasks.py" prepare "$out" "$root/p03/plan.json"
        cd "$out"
        sha256sum tables.npz inputs.json > input.lock
        chmod a-w tables.npz inputs.json input.lock
        ;;
    run)
        (cd "$out" && sha256sum --quiet -c input.lock)
        "$py" -B "$pkg/mc/tasks.py" run "$out" "$root/solver" "$blas" "$3" "$4" > "$out/part$3.log"
        ;;
    *) exit 2 ;;
esac
echo "ok"
