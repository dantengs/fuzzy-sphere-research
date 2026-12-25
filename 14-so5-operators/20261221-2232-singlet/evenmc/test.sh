#!/bin/bash
set -euo pipefail
cd /nfs/work/researcher/so5_n5_match_20261221
source p03/cluster/env.sh
[[ $SLURM_JOB_NODELIST =~ ^example-node-384-[0-4]$ && $SLURM_JOB_PARTITION == normal && $SLURM_CPUS_PER_TASK == 1 ]]
printf '%s  evenmc/test.lock\n' "$1" | sha256sum --quiet -c -
sha256sum --quiet -c evenmc/test.lock
sha256sum --quiet -c sameven/code.lock
export PYTHONPATH="$root/core:$root:$root/p06/compare:$root/score"
out=evenmc/test
mkdir -m 700 "$out"
for test in synthetic n5; do
    "$py" -B score/rss.py "$out/$test" "$py" -B evenmc/regress.py "$test" > "$out/$test.log" 2>&1
done
sha256sum --quiet -c evenmc/test.lock
sha256sum --quiet -c sameven/code.lock
cd "$out"
files=(*.json *.log *.csv continuum/*.npz continuum/*.json continuum/pred/*.json step/*.npz c/*.json raw/*.json raw/*.csv)
sha256sum "${files[@]}" > seal
chmod 400 "${files[@]}" seal
sha256sum --quiet -c seal
touch complete
sha256sum seal review.json synthetic.json
