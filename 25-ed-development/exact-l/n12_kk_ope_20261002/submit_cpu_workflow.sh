#!/bin/bash
set -euo pipefail
ROOT=/nfs/work/researcher/ZhouN12KKOPE_20261002_cpu
exec 9>"$ROOT/receipts/submission.lock"
flock -n 9 || exit 73
cd "$ROOT/code"
sha256sum -c deployment.sha256
for f in benchmark.sbatch submit.sbatch run_pipeline.sh smoke_all.sh;do bash -n "$f";done
if [[ -s "$ROOT/receipts/benchmark.txt" ]];then
    bench=$(head -n1 "$ROOT/receipts/benchmark.txt")
else
    active=$(squeue -h -u "$(id -un)" -n N12ThreadSweep -o '%i')
    [[ -z "$active" ]]||{ echo "Existing benchmark $active";exit 73; }
    response=$(sbatch --parsable benchmark.sbatch)
    [[ "$response" =~ ^[0-9]+([\;].*)?$ ]]||exit 74
    bench=${response%%;*}
    printf '%s\n%s\n' "$bench" "$(date -u +%FT%TZ)" > "$ROOT/receipts/benchmark.txt"
fi
if [[ -s "$ROOT/receipts/production.txt" ]];then
    prod=$(head -n1 "$ROOT/receipts/production.txt")
else
    active=$(squeue -h -u "$(id -un)" -n N12FixedG_KK_OPE_CPU -o '%i')
    [[ -z "$active" ]]||{ echo "Existing production $active";exit 73; }
    response=$(sbatch --parsable --dependency="afterok:$bench" submit.sbatch)
    [[ "$response" =~ ^[0-9]+([\;].*)?$ ]]||exit 74
    prod=${response%%;*}
    printf '%s\n%s\nafterok:%s\n' "$prod" "$(date -u +%FT%TZ)" "$bench" > "$ROOT/receipts/production.txt"
fi
echo "BENCHMARK_JOB=$bench PRODUCTION_JOB=$prod"
scontrol show job "$bench" -o | tee "$ROOT/receipts/benchmark-initial.txt"
scontrol show job "$prod" -o | tee "$ROOT/receipts/production-initial.txt"
