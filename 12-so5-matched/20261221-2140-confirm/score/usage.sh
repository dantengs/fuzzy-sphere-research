#!/bin/bash
set -euo pipefail
cd /nfs/work/researcher/so5_n5_match_20261221
source p03/cluster/env.sh
[[ "$SLURM_JOB_NODELIST" = example-node-384-2 && "$SLURM_JOB_PARTITION" = normal ]]
printf '%s  score/usage.lock\n' "$1" | sha256sum --quiet -c -
sha256sum --quiet -c score/usage.lock
mkdir -m 700 score/resource01
"$py" -B score/rss.py score/resource01/usage "$py" -B score/usage.py > score/resource01/runtime.log 2>&1
sha256sum --quiet -c score/usage.lock
cd score/resource01
sha256sum report.json usage.time.json usage.rss.csv runtime.log > seal
chmod 400 report.json usage.time.json usage.rss.csv runtime.log seal
sha256sum --quiet -c seal
touch complete
sha256sum seal
