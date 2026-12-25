#!/bin/bash
# Run once, from a fresh v1/ directory in the isolated reference root.
set -euo pipefail
umask 077
src=$PWD
old=/nfs/work/researcher/so5_n5_match_20261221
[[ "$src" == /nfs/work/researcher/so5_n5_angle_20261222/reference/v1 ]]
mkdir inputs
(
    cd "$old"
    sha256sum --quiet -c "$src/parents.sha256"
    while read -r digest path; do
        install -D -m 0400 "$path" "$src/inputs/$path"
    done < "$src/parents.sha256"
)
(cd inputs && sha256sum --quiet -c "$src/parents.sha256")
# Only the two pure CG helpers are needed. Do not import the parent
# fixed-field audit, its MC dependencies or its runner.
sed -n -e '/^from math import sqrt$/p' -e '/^import numpy as np$/p' \
    -e '/^def require(/,/^def action(/{ /^def action(/!p; }' \
    inputs/scalar_pairs/v1/audit.py > inputs/ladder.py
grep -q '^def ladder(k):' inputs/ladder.py
find . -type f ! -name LOCK.sha256 -print0 | LC_ALL=C sort -z | xargs -0 sha256sum > LOCK.sha256
sha256sum --quiet -c LOCK.sha256
chmod -R a-w "$src"
sha256sum LOCK.sha256
