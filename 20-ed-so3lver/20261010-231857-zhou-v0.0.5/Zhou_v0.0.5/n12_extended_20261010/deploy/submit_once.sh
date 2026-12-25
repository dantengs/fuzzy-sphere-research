#!/bin/bash
set -euo pipefail
ROOT=/nfs/work/researcher/Zhou005_N12Extended_20261010
kind=${1:?usage: submit_once.sh ope|primary [dependency_jobid]}
[[ "$kind" == ope || "$kind" == primary ]] || exit 64
exec 8>"$ROOT/receipts/submit-$kind.lock"
flock -n 8 || exit 73
receipt=$ROOT/receipts/${kind}_job_id.txt
if [[ -s "$receipt" ]]; then
    echo "ALREADY_SUBMITTED $kind $(cat "$receipt")"
    exit 0
fi
if [[ "$kind" == ope ]]; then name=Zhou005_N12_ExtendedOPE; else name=Zhou005_N12_PrimaryAudit; fi
active=$(squeue -u "$USER" -h -n "$name" -o '%i')
if [[ -n "$active" ]]; then
    echo "EXISTING_ACTIVE_JOB_WITHOUT_RECEIPT $name $active" >&2
    exit 75
fi
cd "$ROOT"
sha256sum -c deployment.sha256
args=()
if [[ "$kind" == primary ]]; then
    dependency=${2:?primary requires the OPE job ID}
    [[ "$dependency" =~ ^[0-9]+$ ]] || exit 64
    args+=("--dependency=afterok:$dependency")
fi
jobid=$(sbatch --parsable "${args[@]}" "deploy/$kind.sbatch")
printf '%s\n' "$jobid" > "$receipt"
echo "SUBMITTED $kind $jobid"
scontrol show job "$jobid"
