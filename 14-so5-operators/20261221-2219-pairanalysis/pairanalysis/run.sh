#!/bin/bash
# Released phases only. Arguments n, code lock SHA, input lock SHA.
set -euo pipefail
cd /nfs/work/researcher/so5_n5_match_20261221
source p03/cluster/env.sh
[[ $SLURM_JOB_NODELIST =~ ^example-node-384-[0-4]$ && $SLURM_JOB_PARTITION == normal && $SLURM_CPUS_PER_TASK == 1 ]]
n=$1
[[ $n == 5 || $n == 8 ]]
out="$root/pairanalysis/N$n"
validate() {
    printf '%s  pairanalysis/code.lock\n%s  %s.lock\n' "$1" "$2" "$out" | sha256sum --quiet -c -
    sha256sum --quiet -c pairanalysis/code.lock
    sha256sum --quiet -c "$out.lock"
    (cd routeE && sha256sum --quiet -c protocol.sha256)
    if [[ $n == 8 ]]; then
        (cd pairanalysis/N5 && test -e complete && sha256sum --quiet -c seal &&
            grep -Fxq '  "passed": true,' review.json)
    fi
}
validate "$2" "$3"
mapfile -t paths < "$out.sources"
mkdir -m 700 "$out" "$out/inputs"
printf '%s\n' "$@" > "$out/contract"
exec 3>&1
exec > "$out/runtime.log" 2>&1
timed() {
    local phase=$1
    shift
    "$py" -B "$root/score/rss.py" "$out/$phase" "$py" -B "$root/pairanalysis/$phase.py" "$@"
}
timed handoff "$n" "${paths[0]}" "${paths[1]}" "$out/inputs"
export PYTHONPATH="$root/routeE"
(
    cd "$out"
    sha256sum inputs/{a,b}.npz > inputs.lock
    chmod 400 inputs/*.npz inputs.lock
    sha256sum --quiet -c inputs.lock
    timed diagnose "$n"
    sha256sum --quiet -c inputs.lock
    sha256sum contract inputs.lock {reference,full}/{a,b,controls}.json > prediction.seal
    chmod 400 contract prediction.seal {reference,full}/*.json
    sha256sum --quiet -c prediction.seal
)
validate "$2" "$3"
timed verify "$n" "${paths[1]}" "${paths[2]}" "$out"
validate "$2" "$3"
cd "$out"
sha256sum --quiet -c inputs.lock
sha256sum --quiet -c prediction.seal
files=(contract inputs.lock inputs/*.npz prediction.seal {reference,full}/*.json *.json *.rss.csv runtime.log)
sha256sum "${files[@]}" > seal
chmod 400 "${files[@]}" seal
sha256sum --quiet -c seal
touch complete
sha256sum seal prediction.seal review.json >&3
