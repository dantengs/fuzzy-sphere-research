#!/bin/bash
set -euo pipefail
cd /nfs/work/researcher/so5_n5_match_20261221
source p03/cluster/env.sh
run=$root/routeA/d1
exec >"$run/log" 2>&1
date -u --iso-8601=seconds
hostname
sha256sum --quiet -c "$run/sources.sha256"
sha256sum --quiet -c routeA/f2/archive.sha256
(cd routeA/e1/exact && for k in a b merge; do sha256sum --quiet -c "$k.lock"; done)
for dir in table est comparison; do (cd routeA/s1/$dir && sha256sum --quiet -c seal); done
"$py" -B "$root/p08/cluster/timed.py" "$run/summary.time" "$py" -B \
    "$run/src/diagnostics.py" "$root/routeA" "$run/data"
cd "$run/data"
cp "$root/routeA/s1/comparison/raw.csv" .
sha256sum *.csv crosscheck.json > seal
chmod a-w *.csv crosscheck.json seal
touch "$run/complete"
date -u --iso-8601=seconds
