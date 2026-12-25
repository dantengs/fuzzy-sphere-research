#!/bin/bash
set -euo pipefail
ROOT=/nfs/work/researcher/Zhou_v005_ParallelTune_20261006
exec 8>"$ROOT/submission.lock"
flock -n 8 || exit 73
cd "$ROOT"
sha256sum -c deployment.sha256
if [[ -s "$ROOT/receipts/benchmark_job.txt" ]]; then
    benchmark=$(cat "$ROOT/receipts/benchmark_job.txt")
else
    benchmark=$(sbatch --parsable deploy/benchmark.sbatch)
    printf '%s\n' "$benchmark" > "$ROOT/receipts/benchmark_job.txt"
fi
if [[ -s "$ROOT/receipts/tuning_job.txt" ]]; then
    tuning=$(cat "$ROOT/receipts/tuning_job.txt")
else
    tuning=$(sbatch --parsable --dependency="afterok:$benchmark" deploy/tuning.sbatch)
    printf '%s\n' "$tuning" > "$ROOT/receipts/tuning_job.txt"
fi
echo "BENCHMARK_JOB=$benchmark N12_TUNING_JOB=$tuning"
scontrol show job "$benchmark"
scontrol show job "$tuning"
