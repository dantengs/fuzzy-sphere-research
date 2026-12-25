#!/bin/bash
set -euo pipefail
cd /nfs/work/researcher/so5_n5_match_20261221
source p03/cluster/env.sh
printf '%s  routeB/postlock.sha256\n' "$1" | sha256sum --quiet -c -
sha256sum -c --quiet routeB/postlock.sha256
sha256sum -c --quiet routeB/lock.sha256
(cd routeB/trial1 && sha256sum --quiet -c final.seal && sha256sum --quiet -c pilot.seal && sha256sum --quiet -c main.seal)
/usr/bin/time -v -o routeB/diagnose.time "$py" -B routeB/influence.py
cd routeB/diagnostic1
sha256sum *.csv *.json > seal
chmod a-w *.csv *.json seal
sha256sum seal
touch complete
