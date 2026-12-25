#!/bin/bash
set -euo pipefail
ROOT=/nfs/work/researcher/ZhouN12FreezePilot_20261001_retry2
exec 8>"$ROOT/submission_receipts/submit.lock"
flock -n 8 || { echo 'Another submission is in progress' >&2; exit 73; }
RECEIPT=$ROOT/submission_receipts/first_submission.txt
if [[ -s "$RECEIPT" ]]; then
    echo 'Existing submission receipt; not submitting again'
    cat "$RECEIPT"
    exit 0
fi
active=$(squeue -h -u "$(id -un)" -n ZhouN12FreezePilotR2 -o '%i %T %N')
[[ -z "$active" ]] || { printf 'Existing active task: %s\n' "$active" >&2; exit 73; }
cd "$ROOT/code"
sha256sum -c deployment.sha256
bash -n submit_n12.sbatch
job=$(sbatch --parsable submit_n12.sbatch)
[[ "$job" =~ ^[0-9]+([\;].*)?$ ]] || { echo "Uncertain submission response: $job" >&2; exit 74; }
jobid=${job%%;*}
{
    printf 'job_id=%s\n' "$jobid"
    printf 'submitted_at_utc=%s\n' "$(date -u +%FT%TZ)"
    printf 'script_sha256=%s\n' "$(sha256sum submit_n12.sbatch | cut -d' ' -f1)"
    printf 'manifest_sha256=%s\n' "$(sha256sum deployment.sha256 | cut -d' ' -f1)"
    printf 'root=%s\n' "$ROOT"
    printf 'scope=N12 ordinary Lanczos; four selected blocks; k10; provisional g=0.9753477137817606\n'
} > "$RECEIPT"
cat "$RECEIPT"
scontrol show job "$jobid" -o | tee "$ROOT/submission_receipts/job-${jobid}-initial.txt"
