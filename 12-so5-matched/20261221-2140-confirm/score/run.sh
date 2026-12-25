#!/bin/bash
set -euo pipefail
cd /nfs/work/researcher/so5_n5_match_20261221
source p03/cluster/env.sh
[[ "$SLURM_JOB_NODELIST" = example-node-384-2 && "$SLURM_JOB_PARTITION" = normal ]]
printf '%s  score/compare.lock\n' "$1" | sha256sum --quiet -c -
sha256sum -c --quiet score/compare.lock
sha256sum -c --quiet score/inputs.sha256
for d in ed01/continuum ed01/pred mc01 results01 fit02/pred fit02/diagnose routeA/e1/pred; do
    (cd "$d" && sha256sum --quiet -c seal)
done
(cd routeC && sha256sum --quiet -c exact-43107/sealed.sha256 && sha256sum --quiet -c mc-43173/sealed.sha256)
out="$root/score/sealed01"
mkdir -m 700 "$out"
exec 3>&1
exec > "$out/runtime.log" 2>&1
date -u --iso-8601=seconds
hostname
printf '%s\n' "$SLURM_JOB_ID"
PYTHONPATH="$root/p03/compare" "$py" -B p08/cluster/timed.py "$out/usage.json" "$py" -B score/compare.py "$out"
sha256sum -c --quiet score/inputs.sha256
sha256sum -c --quiet score/compare.lock
date -u --iso-8601=seconds
cd "$out"
sha256sum spectra.csv usage.json runtime.log > seal
chmod 400 spectra.csv usage.json runtime.log seal
sha256sum --quiet -c seal
touch complete
sha256sum seal >&3
