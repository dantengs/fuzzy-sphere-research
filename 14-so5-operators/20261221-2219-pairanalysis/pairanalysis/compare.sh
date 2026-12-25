#!/bin/bash
# A separate, post-seal allocation. Arguments compare SHA, N8 input SHA, N8 seal, prediction SHA.
set -euo pipefail
cd /nfs/work/researcher/so5_n5_match_20261221
source p03/cluster/env.sh
[[ $SLURM_JOB_NODELIST =~ ^example-node-384-[0-4]$ && $SLURM_JOB_PARTITION == normal && $SLURM_CPUS_PER_TASK == 1 ]]
[[ $# == 4 ]]
check() {
    [[ $1 =~ ^[0-9a-f]{64}$ ]]
    printf '%s  %s\n' "$1" "$2" | sha256sum --quiet -c -
}
verify() {
    check "$1" pairanalysis/compare.lock
    sha256sum --quiet -c pairanalysis/compare.lock
    check "$2" pairanalysis/N8.lock
    sha256sum --quiet -c pairanalysis/N8.lock
    test -e pairanalysis/N8/complete
    check "$3" pairanalysis/N8/seal
    check "$4" pairanalysis/N8/prediction.seal
    (cd pairanalysis/N8 && sha256sum --quiet -c seal && sha256sum --quiet -c prediction.seal)
    grep -Fxq '  "passed": true,' pairanalysis/N8/review.json
    check c35709dee6869b62e718394b66a6b975b681e771703649be894a6f507d491cc7 rank8/ab_gate/seal
    (cd rank8/ab_gate && sha256sum --quiet -c seal)
    check 53d55f5a6356f04854d3121e8c38a31ebda6de6bab0f3fc36e85e8a9f366e384 fuzz_sparse/r2/43224/start1.sealed.json
    sha256sum --quiet -c rank8/ab_gate/target.sha256
}
verify "$@"
out=pairanalysis/checked8
mkdir -m 700 "$out"
printf '%s\n' "$@" > "$out/contract"
export PYTHONPATH="$root/rank8:$root/p03/compare"
"$py" -B score/rss.py "$out/usage" "$py" -B pairanalysis/compare.py > "$out/runtime.log" 2>&1
verify "$@"
cd "$out"
sha256sum details.json review.json contract runtime.log usage.time.json usage.rss.csv > seal
chmod 400 details.json review.json contract runtime.log usage.time.json usage.rss.csv seal
sha256sum --quiet -c seal
touch complete
sha256sum seal review.json
