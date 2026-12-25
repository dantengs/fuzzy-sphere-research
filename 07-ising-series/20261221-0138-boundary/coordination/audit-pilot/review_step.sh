#!/bin/bash
# Verify each new immutable comparison input once, before evaluating its stage.
set -euo pipefail
umask 077
cd /nfs/work/researcher/ising_onegap_n5_20261221_boundary
mode=$1
stage=$2
attempt=$3
test "$mode" = review
test "$SLURM_CPUS_PER_TASK" = 1
case "$SLURMD_NODENAME" in epyc9755-*) ;; *) exit 3 ;; esac
sha256sum -c --quiet "$attempt/launch.sha256" review/v1-review.sha256
py=/nfs/work/researcher/ising_af_gk_v3_20261220_ops/runtime/bin/python
if [ "$stage" = precheck ]; then
    "$py" -B -E -s review/verify_boundary.py selftest > "$attempt/moments.log"
else
    "$py" -B -E -s review/verify_boundary.py "$stage" "$PWD/review/inputs/mc/$stage" > "$attempt/moments.log"
fi
grep -Fxq 'Moment verification passed' "$attempt/moments.log"
exec /bin/bash "$PWD/review/sealed_step.sh" "$mode" "$stage" "$attempt"
