#!/bin/bash
set -euo pipefail
cd /nfs/work/researcher/so5_n5_match_20261221
source p03/cluster/env.sh
cd routeC
stage=$1
task="$stage-$SLURM_JOB_ID"
mkdir "$task"
sha256sum --check "$stage-v2.sha256" > "$task/verified"
date -u +"%FT%TZ" > "$task/start"
hostname > "$task/host"
timed() {
    local label=$1
    shift
    "$py" -B - "$task/$label.usage" "$@" > "$task/$label.stdout" 2> "$task/$label.stderr" <<'PY'
import resource, subprocess, sys, time
start = time.monotonic()
result = subprocess.run([sys.executable, "-B", *sys.argv[2:]])
usage = resource.getrusage(resource.RUSAGE_CHILDREN)
with open(sys.argv[1], "x") as f:
    print(f"wall_s={time.monotonic()-start:.3f} peak_kib={usage.ru_maxrss} exit={result.returncode}", file=f)
sys.exit(result.returncode)
PY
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
