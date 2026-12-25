#!/bin/bash
set -euo pipefail
cd '/nfs/work/researcher/O5IndependentFits_v007_20261009_634acfe3'
exec 9>submission.lock
flock -n 9 || exit 2
sha256sum --check --quiet source.sha256
for file in *.sbatch; do bash -n "$file"; done
if [[ ! -s preflight.jobid ]]; then sbatch --parsable preflight.sbatch > preflight.jobid; fi
pre=$(cat preflight.jobid)
[[ "$pre" =~ ^[0-9]+$ ]] || exit 3
echo "PREFLIGHT=$pre"
dependency=''
for n in 5 6 7 8 9 10; do
    if [[ ! -s n$n.jobid ]]; then sbatch --parsable --dependency=afterok:$pre n$n.sbatch > n$n.jobid; fi
    id=$(cat n$n.jobid)
    [[ "$id" =~ ^[0-9]+$ ]] || exit 4
    echo "N$n=$id"
    dependency="$dependency:$id"
done
if [[ ! -s extrapolate.jobid ]]; then sbatch --parsable --dependency=afterany$dependency extrapolate.sbatch > extrapolate.jobid; fi
echo "EXTRAPOLATE=$(cat extrapolate.jobid)"
