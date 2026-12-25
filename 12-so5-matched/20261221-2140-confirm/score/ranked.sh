#!/bin/bash
set -euo pipefail
cd /nfs/work/researcher/so5_n5_match_20261221
source p03/cluster/env.sh
[[ "$SLURM_JOB_NODELIST" = example-node-384-2 && "$SLURM_JOB_PARTITION" = normal ]]
caseid=$1
[[ "$caseid" =~ ^(old|fresh)-(E|F)$ ]]
printf '%s  score/%s.lock\n' "$2" "$caseid" | sha256sum --quiet -c -
sha256sum --quiet -c "score/$caseid.lock"
sha256sum --quiet -c score/ranker.lock
(cd ed01/continuum && sha256sum --quiet -c seal)
if [[ "$caseid" == old-* ]]; then (cd results01 && sha256sum --quiet -c seal); fi
out="$root/score/sealed-$caseid"
mkdir -m 700 "$out"
exec 3>&1
exec > "$out/runtime.log" 2>&1
date -u --iso-8601=seconds
hostname
echo "$SLURM_JOB_ID"
PYTHONPATH="$root/p03/compare" "$py" -B score/rss.py "$out/usage" "$py" -B score/ranked.py "score/$caseid.case" "$out"
sha256sum --quiet -c "score/$caseid.lock"
sha256sum --quiet -c score/ranker.lock
date -u --iso-8601=seconds
cd "$out"
sha256sum *.csv *.json runtime.log > seal
chmod 400 *.csv *.json runtime.log seal
sha256sum --quiet -c seal
touch complete
sha256sum seal >&3
