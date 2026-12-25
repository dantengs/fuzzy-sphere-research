#!/bin/bash
# Run from an isolated test directory only after successful N=6 and N=8 checks.
# The first argument is the historical archive. The second is the local
# results_cluster/n10_jt/N10.sha256 shipped together with this script.
set -euo pipefail
umask 077
origin="$(realpath -- "$1")"
manifest="$(realpath -- "$2")"
[[ "$origin" == "/work/example/dqcp_dmrg/v0.4.0/n10-jt-01" ]]
[[ ! -e public && ! -L public ]]
mkdir public
grep -E '  N10-(current|stress)/((input|result|checked)\.json|checkpoints/generation_00000005/(COMPLETE|manifest\.json))$' "$manifest" > public/copy.sha256
test "$(wc -l < public/copy.sha256)" -eq 10
for role in current stress; do
    src="$origin/N10-$role"
    dst="public/N10-$role"
    gen=checkpoints/generation_00000005
    test -d "$src/$gen"
    if find "$src/$gen" -type l -print -quit | grep -q .; then
        echo "refusing symlinked checkpoint" >&2
        exit 1
    fi
    mkdir -p "$dst/checkpoints"
    cp "$src"/{input,checked,result}.json "$dst/"
    cp -R "$src/$gen" "$dst/checkpoints/"
done
(cd public && sha256sum -c copy.sha256)
# checkpoint.restore checks every copied shard against the bound manifest.
