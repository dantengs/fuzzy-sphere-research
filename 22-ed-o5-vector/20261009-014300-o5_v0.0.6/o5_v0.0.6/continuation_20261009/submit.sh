#!/bin/bash
set -euo pipefail
cd /nfs/work/researcher/O5LowLRawOPE_v006_20261006_e55af00e
exec 9>continuation_20261009/submission.lock
flock -n 9 || exit 2
sha256sum --check --quiet source.sha256
bash -n continuation_20261009/resume.sbatch
if [[ ! -s continuation_20261009/jobid ]]; then
    /cluster/releases/current/software/python/3.13.15/bin/python3 continuation_20261009/prepare_resume.py "$PWD" --apply
    sbatch --parsable continuation_20261009/resume.sbatch > continuation_20261009/jobid
fi
job=$(cat continuation_20261009/jobid)
[[ "$job" =~ ^[0-9]+$ ]] || exit 3
echo "CONTINUATION_JOB_ID=$job"
squeue -j "$job" -o '%.18i %.28j %.10T %.30R'
