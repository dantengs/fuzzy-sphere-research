#!/bin/bash
set -euo pipefail
cd /nfs/work/researcher/so5_n5_match_20261221
source p03/cluster/env.sh
[[ "$SLURM_JOB_NODELIST" = example-node-384-2 && "$SLURM_JOB_PARTITION" = normal ]]
part="$1"
[[ "$part" == D || "$part" == Fuzz ]]
printf '%s  score/%s.lock\n' "$2" "$part" | sha256sum --quiet -c -
sha256sum --quiet -c "score/$part.lock"
(cd ed01/continuum && sha256sum -c --quiet seal)
case "$part" in
    Fuzz)
        cmp -s fuzz/r1/43179/{cold,warm}.sealed.json
        ;;
    D)
        job=$(cat score/D.job)
        [[ "$job" == 43185 ]]
        (cd routeD && sha256sum -c --quiet exact-43182/sealed.sha256 && sha256sum -c --quiet "mc-$job/sealed.sha256")
        ;;
esac
out="$root/score/sealed-$part"
mkdir -m 700 "$out"
exec 3>&1
exec > "$out/runtime.log" 2>&1
date -u --iso-8601=seconds
hostname
echo "$SLURM_JOB_ID"
PYTHONPATH="$root/p03/compare" "$py" -B p08/cluster/timed.py "$out/usage.json" "$py" -B score/extensions.py "$part" "$out"
sha256sum --quiet -c "score/$part.lock"
date -u --iso-8601=seconds
cd "$out"
sha256sum *.csv *.json runtime.log > seal
chmod 400 *.csv *.json runtime.log seal
sha256sum --quiet -c seal
touch complete
sha256sum seal >&3
