#!/bin/bash
set -euo pipefail
source /nfs/work/researcher/Zhou005_N12Deeper_20261010/deploy/environment.sh
cd "$ROOT"
exec 8>receipts/submit.lock
flock -n 8 || exit 73
if [[ -f receipts/submitted_job_id.txt ]]; then
    cat receipts/submitted_job_id.txt
    exit 0
fi
matching_jobs=$(squeue -h -u researcher -n Zhou005_N12K40_KK_OPE -o '%i')
if [[ -n "$matching_jobs" ]]; then
    echo 'Matching active job exists; inspect before retry' >&2
    exit 74
fi
sha256sum -c deployment.sha256 > receipts/pre_submit_checksums.txt
"$PYTHON" deploy/preflight.py "$ROOT" > receipts/preflight.json
job=$(sbatch --parsable deploy/production.sbatch)
[[ "$job" =~ ^[0-9]+$ ]] || { printf '%s\n' "$job" > receipts/ambiguous_submission.txt; exit 75; }
printf '%s\n' "$job" > receipts/submitted_job_id.txt
date -u +%FT%TZ > receipts/submitted_utc.txt
scontrol show job "$job" > receipts/submission.txt
printf 'SUBMITTED_JOB_ID=%s\n' "$job"
