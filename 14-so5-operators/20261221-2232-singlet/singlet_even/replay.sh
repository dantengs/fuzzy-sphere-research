#!/bin/bash
# One existing aggregate, no sampler. Only a 64-deletion replay and manufactured curves.
set -euo pipefail
cd /nfs/work/researcher/so5_n5_match_20261221
source p03/cluster/env.sh
[[ "$SLURM_JOB_NODELIST" =~ ^example-node-384-[0-4]$ && $SLURM_JOB_PARTITION == normal && $SLURM_CPUS_PER_TASK == 1 ]]
printf '%s  sameven/replay.lock\n' "$1" | sha256sum --quiet -c -
sha256sum --quiet -c sameven/replay.lock
sha256sum --quiet -c sameven/code.lock
old=score/fresh01
out=sameven/replay5
(cd "$old/aggregate" && sha256sum --quiet -c seal)
mkdir -m 700 "$out"
exec 3>&1
exec > "$out/runtime.log" 2>&1
timed() {
    local phase=$1
    shift
    "$py" -B score/rss.py "$out/$phase" "$py" -B "$@"
}
timed synthetic -m sameven.synthetic "$out/synthetic.json"
grep -Fxq '  "passed": true,' "$out/synthetic.json"
timed pack -m sameven pack 5 "$old/aggregate/combined.npz" "$out/inputs.npz" --plan "$old/plan.json"
digest=$(sha256sum "$out/inputs.npz" | cut -d" " -f1)
timed predict -m sameven predict 5 "$out/inputs.npz" "$out/mc.json" --sha256 "$digest"
(cd "$out" && sha256sum inputs.npz mc.json > prediction.seal && chmod 400 prediction.seal &&
    sha256sum --quiet -c prediction.seal)
(cd "$old/pred-E" && sha256sum --quiet -c seal)
timed compare sameven/verify.py
sha256sum --quiet -c sameven/code.lock
sha256sum --quiet -c sameven/replay.lock
cd "$out"
sha256sum --quiet -c prediction.seal
sha256sum prediction.seal inputs.npz *.json *.rss.csv runtime.log > seal
chmod 400 seal inputs.npz *.json *.rss.csv runtime.log
sha256sum --quiet -c seal
touch complete
sha256sum seal prediction.seal review.json synthetic.json >&3
