#!/bin/bash
set -euo pipefail
ROOT=/nfs/work/researcher/ZhouN12KKOPE_20261002
exec 8>"$ROOT/receipts/submit.lock"
flock -n 8 || exit 73
if [[ -s "$ROOT/receipts/submitted.txt" ]]; then cat "$ROOT/receipts/submitted.txt";exit 0;fi
active=$(squeue -h -u "$(id -un)" -n N12FixedG_KK_OPE -o '%i %T')
[[ -z "$active" ]] || { echo "Existing active job: $active" >&2;exit 73; }
cd "$ROOT/code"
sha256sum -c deployment.sha256
bash -n submit.sbatch run_pipeline.sh smoke_all.sh
job=$(sbatch --parsable submit.sbatch)
[[ "$job" =~ ^[0-9]+([\;].*)?$ ]] || { echo "Uncertain response: $job";exit 74; }
id=${job%%;*}
{
    printf 'job_id=%s\nsubmitted_utc=%s\n' "$id" "$(date -u +%FT%TZ)"
    printf 'manifest_sha256=%s\n' "$(sha256sum deployment.sha256 | cut -d' ' -f1)"
    printf 'scope=N12 fixedg=0.9753477137817606 KK41source OPEfourchannels; ordinaryLanczos; noCouplingTuning\n'
} > "$ROOT/receipts/submitted.txt"
cat "$ROOT/receipts/submitted.txt"
scontrol show job "$id" -o | tee "$ROOT/receipts/job-${id}-initial.txt"
