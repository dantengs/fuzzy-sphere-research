#!/bin/bash
# Freeze case paths and supplied external digests without opening prediction records.
set -euo pipefail
cd /nfs/work/researcher/so5_n5_match_20261221
source p03/cluster/env.sh
set -o noclobber
scope=$1; route=$2; exact=$3; mc=$4; eh=$5; mh=$6; code=$7
[[ $scope =~ ^(old|fresh)$ && $route =~ ^(E|F)$ && $exact =~ ^[0-9]+$ ]]
printf '%s  score/ranker.lock\n' "$code" | sha256sum -c --quiet -
sha256sum --quiet -c score/ranker.lock
base="route$route"
p="score/$scope-$route"
check_task() {
    (cd "$base" && printf '%s  %s/sealed.sha256\n' "$2" "$1" | sha256sum --quiet -c - &&
     sha256sum --quiet -c "$1/sealed.sha256")
}
check_task "exact-$exact" "$eh"
ep="$base/exact-$exact"
files=(score/ranker.lock "$ep"/sealed.sha256 "$ep"/predictions/{a,b,c}.json "$base"/protocol.sha256)
if [[ $scope == old ]]; then
    files+=(results01/seal results01/quality.json)
    if [[ "$mc" == none && "$mh" == none ]]; then
        value=null
    else
        [[ "$mc" =~ ^[0-9]+$ ]]
        check_task "mc-$mc" "$mh"
        files+=("$base/mc-$mc/sealed.sha256" "$base/mc-$mc/predictions/mc.json")
        value="\"$base/mc-$mc/predictions/mc.json\""
    fi
else
    [[ "$mc" == shared ]]
    parent="score/fresh01"
    (cd "$parent/pred-$route" && printf '%s  seal\n' "$mh" | sha256sum --quiet -c - && sha256sum --quiet -c seal)
    (cd "$parent/raw" && sha256sum --quiet -c seal)
    files+=("$parent/raw/seal" "$parent/raw/review.json" "$parent/pred-$route/seal" "$parent/pred-$route/mc.json"
            "$parent/decision.json" "score/old-$route.case" "score/old-$route.lock")
    value="\"$parent/pred-$route/mc.json\""
fi
printf '{"route":"%s","scope":"%s","exact_dir":"%s/predictions","mc_json":%s}\n' "$route" "$scope" "$ep" "$value" > "$p.case"
sha256sum "$p.case" "${files[@]}" > "$p.lock"
chmod 400 "$p.case" "$p.lock"
sha256sum "$p.lock"
