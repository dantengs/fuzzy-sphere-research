#!/bin/bash
# Check deterministic random-stream provenance. This step never evaluates a physical observable.
set -euo pipefail
umask 077
cd /nfs/work/researcher/ising_onegap_n5_20261221_boundary
test "$1" = review
stage=$2
attempt=$3
test "$SLURM_CPUS_PER_TASK" = 1
case "$SLURMD_NODENAME" in epyc9755-*) ;; *) exit 3 ;; esac
sha256sum -c --quiet "$attempt/launch.sha256" review/v1-review.sha256
py=/nfs/work/researcher/ising_af_gk_v3_20261220_ops/runtime/bin/python
if [ "$stage" = precheck ]; then
    "$py" -B -E -s review/check_boundary_stream.py selftest > "$attempt/stream.log"
else
    "$py" -B -E -s review/check_boundary_stream.py "$stage" "$PWD/review/inputs/mc/$stage" > "$attempt/stream.log"
fi
grep -Fxq 'Stream provenance passed' "$attempt/stream.log"
exec /bin/bash "$PWD/review/review_step.sh" "$@"
