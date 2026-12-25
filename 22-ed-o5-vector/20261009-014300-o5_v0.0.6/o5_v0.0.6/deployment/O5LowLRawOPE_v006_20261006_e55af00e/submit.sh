#!/bin/bash
set -euo pipefail
cd '/nfs/work/researcher/O5LowLRawOPE_v006_20261006_e55af00e'
exec 9>submission.lock
flock -n 9 || { echo 'another submitter holds this release lock' >&2; exit 2; }
sha256sum --check --quiet source.sha256
bash -n preflight.sbatch
bash -n production.sbatch
if [[ ! -s preflight.jobid ]]; then
    sbatch --parsable preflight.sbatch > preflight.jobid
fi
preflight=$(cat preflight.jobid)
[[ "$preflight" =~ ^[0-9]+$ ]] || exit 3
if [[ ! -s production.jobid ]]; then
    sbatch --parsable --dependency=afterok:$preflight production.sbatch > production.jobid
fi
production=$(cat production.jobid)
[[ "$production" =~ ^[0-9]+$ ]] || exit 4
echo "PREFLIGHT_JOB_ID=$preflight"
echo "PRODUCTION_JOB_ID=$production"
squeue -j "$preflight,$production" -o '%.18i %.28j %.10T %.30R'
