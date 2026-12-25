#!/bin/bash
# Hashing only. Arguments n, source job, complete SHA, sealed.json SHA, code SHA, [N5 seal].
set -euo pipefail
cd /nfs/work/researcher/so5_n5_match_20261221
source p03/cluster/env.sh
set -o noclobber
n=$1
[[ $2 =~ ^[0-9]+$ ]]
src=pairdiag/r1/attempt-$2
check() {
    [[ $1 =~ ^[0-9a-f]{64}$ ]]
    printf '%s  %s\n' "$1" "$2" | sha256sum --quiet -c -
}
check "$3" "$src/complete"
check "$4" "$src/sealed.json"
check "$5" pairanalysis/code.lock
sha256sum --quiet -c pairanalysis/code.lock
case $n in
    5)
        [[ $2 == 43245 && $# == 5 ]]
        old=ed01/continuum
        previous=routeE/exact-43189/predictions
        check 8edc0c2e27a133ac7924b7d6d708dd1e3c0e304b6b01215789832506cee43277 routeE/exact-43189/sealed.sha256
        (cd routeE && sha256sum --quiet -c exact-43189/sealed.sha256)
        ;;
    8)
        [[ $# == 6 ]]
        old=cont_general/r1/attempt-43228/N8/main
        previous=rank8/ab/pred
        (cd pairanalysis/N5 && test -e complete && check "$6" seal && sha256sum --quiet -c seal &&
             grep -Fxq '  "passed": true,' review.json)
        (cd rank8/ab && check 29352a9fb3bec011f6f8e7d4ed17ab94872edbdaa987060de0c5865ea91e29b2 seal &&
             sha256sum --quiet -c seal)
        ;;
    *) exit 2 ;;
esac
p="pairanalysis/N$n"
printf '%s\n' "$src" "$old" "$previous" > "$p.sources"
paths=(pairanalysis/code.lock "$p.sources" "$src"/{sealed.json,complete}
       "$src"/main/mirror/curve{200,300}.npz "$src"/main/fixed/P{4,6}.npz
       "$old"/curve{200,300}.npz "$previous"/{a,b}.json)
if [[ $n == 8 ]]; then paths+=(pairanalysis/N5/{seal,review.json} rank8/ab/seal); fi
sha256sum "${paths[@]}" > "$p.lock"
chmod 400 "$p.sources" "$p.lock"
sha256sum --quiet -c "$p.lock"
sha256sum "$p.lock"
