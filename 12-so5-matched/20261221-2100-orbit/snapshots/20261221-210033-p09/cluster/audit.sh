#!/bin/bash
source "$1/cluster/env.sh"
pkg="$1"; out="$2"; sel="$3"
for file in p03.sha256 "$pkg.sha256"; do sha256sum -c --quiet "$file"; done
(cd mc01 && sha256sum --quiet -c seal)
export PYTHONPATH="$root/core:$root/p03"
"$py" -B "$pkg/cluster/timed.py" "$out/$sel.time" "$py" -B "$pkg/audit/fixed.py" "$root" "$out" "$sel"
echo ok
