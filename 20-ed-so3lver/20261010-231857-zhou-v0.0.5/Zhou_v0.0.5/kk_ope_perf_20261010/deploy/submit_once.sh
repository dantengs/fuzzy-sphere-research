#!/bin/bash
set -euo pipefail
ROOT=/nfs/work/researcher/Zhou005_KKOPE_Perf_20261010
label=${1:?epyc or xeon required}
case "$label" in
 epyc) node=example-node-384-4; cores=256;;
 xeon) node=xeon8488c-1536-0; cores=96;;
 *) exit 64;;
esac
exec 8>"$ROOT/receipts/submit-$label.lock"
flock -n 8 || exit 73
receipt=$ROOT/receipts/job-$label.txt
if [[ -s "$receipt" ]]; then echo "ALREADY_SUBMITTED $label $(cat "$receipt")"; exit 0; fi
name=Zhou005_KKOPE_AB_$label
active=$(squeue -u "$USER" -h -n "$name" -o '%i')
[[ -z "$active" ]] || { echo "Existing matching job $active" >&2; exit 75; }
cd "$ROOT"
sha256sum -c deployment.sha256
job=$(sbatch --parsable --nodelist="$node" --job-name="$name" deploy/benchmark.sbatch "$label" "$cores")
printf '%s\n' "$job" > "$receipt"
echo "SUBMITTED $label $job"
scontrol show job "$job"
