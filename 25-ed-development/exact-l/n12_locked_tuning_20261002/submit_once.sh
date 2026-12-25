#!/bin/bash
set -euo pipefail
ROOT=/nfs/work/researcher/ZhouN12LockedTuning_20261002
exec 8>"$ROOT/submission.lock"
flock -n 8 || exit 73
if [[ -s "$ROOT/receipts/job_id.txt" ]]; then
    echo "ALREADY_SUBMITTED $(cat "$ROOT/receipts/job_id.txt")"
    exit 0
fi
cd "$ROOT/code"
sha256sum -c deployment.sha256
sbatch --test-only --dependency=afterok:3065,afterany:3064 submit.sbatch
jobid=$(sbatch --parsable --dependency=afterok:3065,afterany:3064 submit.sbatch)
printf '%s\n' "$jobid" > "$ROOT/receipts/job_id.txt"
echo "SUBMITTED $jobid"
scontrol show job "$jobid"
