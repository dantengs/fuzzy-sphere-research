#!/bin/bash
set -euo pipefail
cd /nfs/work/researcher/so5_n5_match_20261221
source p03/cluster/env.sh
cd routeC
stage=$1
task="$stage-$SLURM_JOB_ID"
mkdir "$task"
sha256sum --check "$stage.sha256" > "$task/verified"
date -u +"%FT%TZ" > "$task/start"
hostname > "$task/host"
timed() {
    local label=$1
    shift
    /usr/bin/time -f 'wall_s=%e peak_kib=%M exit=%x' -o "$task/$label.usage" \
        "$py" -B "$@" > "$task/$label.stdout" 2> "$task/$label.stderr"
}
case "$stage" in
    synthetic)
        timed synthetic selftest.py
        ;;
    exact|mc)
        timed isolate handoff.py "$stage" "$task"
        timed fitting predict.py "$stage" "$task"
        ;;
    *) exit 2 ;;
esac
date -u +"%FT%TZ" > "$task/complete"
echo "FINISHED $stage $SLURM_JOB_ID"
