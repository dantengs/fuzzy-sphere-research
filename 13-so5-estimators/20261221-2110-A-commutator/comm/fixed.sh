#!/bin/bash
set -euo pipefail
cd /nfs/work/researcher/so5_n5_match_20261221
source p03/cluster/env.sh
run=$root/routeA/f1
chain=${SLURM_ARRAY_TASK_ID:-0}
exec >"$run/logs/$chain.log" 2>&1
date -u --iso-8601=seconds
hostname
sha256sum --quiet -c "$run/sources.sha256"
for f in p03.sha256 p07.sha256; do sha256sum --quiet -c "$f"; done
jq -e '.passed == true' routeA/e1/gate.json > /dev/null
if ((chain)); then
    (cd "$run/rows" && sha256sum --quiet -c 0.lock)
    jq -e '.passed == true' "$run/rows/0.json" > /dev/null
fi
export PYTHONPATH="$root/p03:$root/core:$root/p07/audit"
export TMPDIR="$run/tmp"
"$py" -B "$root/p08/cluster/timed.py" "$run/logs/$chain.time" "$py" -B \
    "$run/src/fixed_replay.py" "$root" "$run" "$blas" "$chain"
(cd "$run/rows" && sha256sum "$chain.npz" "$chain.json" > "$chain.lock")
touch "$run/logs/$chain.complete"
date -u --iso-8601=seconds
