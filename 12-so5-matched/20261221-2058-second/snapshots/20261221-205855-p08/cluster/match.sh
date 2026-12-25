#!/bin/bash
source "$1/cluster/env.sh"
pkg="$1"; mc="$2"; result="$3"
for file in p03.sha256 p04.sha256 p05.sha256 "$pkg.sha256"; do sha256sum -c --quiet "$file"; done
(cd ed01/continuum && sha256sum --quiet -c seal)
(cd ed01/step && sha256sum --quiet -c merge.lock)
(cd ed01/pred && sha256sum --quiet -c seal)
(cd "$mc" && sha256sum --quiet -c seal)
test -e "$mc/complete"
mkdir "$result"
PYTHONPATH="$root/core" "$py" -B "$pkg/cluster/timed.py" "$result/match.time" "$py" -B "$pkg/compare/match.py" "$root/p03/plan.json" "$root/ed01" "$mc" "$result" >"$result/match.log" 2>&1
cd "$result"
sha256sum *.csv *.json > seal
chmod a-w *.csv *.json seal
touch complete
sha256sum seal
