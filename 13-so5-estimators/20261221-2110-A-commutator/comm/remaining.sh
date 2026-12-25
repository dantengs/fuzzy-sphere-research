#!/bin/bash
set -euo pipefail
cd /nfs/work/researcher/so5_n5_match_20261221
source p03/cluster/env.sh
run=$root/routeA/f1
timer=$root/routeA/f2
chain=$SLURM_ARRAY_TASK_ID
exec >"$run/logs/$chain.log" 2>&1
date -u --iso-8601=seconds
hostname
for f in "$timer/sources.sha256" "$run/sources.sha256" p03.sha256 p07.sha256; do
    sha256sum --quiet -c "$f"
done
jq -e '.passed == true' routeA/e1/gate.json > /dev/null
(cd "$run/rows" && sha256sum --quiet -c 0.lock)
jq -e '.passed == true' "$run/rows/0.json" > /dev/null
export PYTHONPATH="$run/src:$root/p03:$root/core:$root/p07/audit"
export TMPDIR="$run/tmp"
"$py" -B "$root/p08/cluster/timed.py" "$run/logs/$chain.time" "$py" -B \
    "$timer/src/timed_replay.py" "$root" "$run" "$blas" "$chain" "$timer/phase/$chain.json"
(cd "$run/rows" && sha256sum "$chain.npz" "$chain.json" > "$chain.lock")
touch "$run/logs/$chain.complete"
date -u --iso-8601=seconds
