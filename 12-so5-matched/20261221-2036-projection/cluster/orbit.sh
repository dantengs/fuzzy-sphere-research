#!/bin/bash
source "$1/cluster/env.sh"
pkg="$1"; out="$2"; sel="$3"
for file in p03.sha256 p07.sha256 "$pkg.sha256";do sha256sum --quiet -c "$file"; done
export PYTHONPATH="$root/core"
"$py" -B "$pkg/cluster/timed.py" "$out/$sel.time" "$py" -B "$pkg/orbit/probe.py" "$root/orbit1" "$root" "$out" "$blas" "$sel"
echo ok
