#!/bin/bash
source "$1/cluster/env.sh"
pkg="$1"; out="$2"
sha256sum --quiet -c p03.sha256
sha256sum --quiet -c p04.sha256
sha256sum --quiet -c "$pkg.sha256"
(cd pq01 && sha256sum -c --quiet input.lock)
for i in {0..4}; do test -f "pq01/part$i.json"; done
mkdir "$out"
exec 3>&1
exec > "$out/record.log" 2>&1
trap 'echo "exit=$?" >&3' EXIT
PYTHONPATH="$root/core" "$py" -B "$pkg/cluster/timed.py" "$out/aggregate.time" "$py" -B "$pkg/mc/aggregate.py" "$root/pq01" "$root/p03/plan.json" "$out" "$root/solver" "$blas"
cd "$out/blind"
"$py" -B "$pkg/cluster/timed.py" "$out/predict.time" "$py" -B "$root/p03/blind/predict.py"
cd "$out"
sha256sum *.npz meta.json blind/* > seal
chmod a-w *.npz meta.json blind/* seal
sha256sum seal >&3
touch complete
