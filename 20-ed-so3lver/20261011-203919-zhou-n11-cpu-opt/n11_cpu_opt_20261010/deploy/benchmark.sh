#!/bin/bash
set -euo pipefail
source /nfs/work/researcher/Zhou005_N11CPUOpt_20261010/deploy/environment.sh
VALIDATION=${VALIDATION:-$ROOT/validation/job-$SLURM_JOB_ID}
test -f "$VALIDATION/scientific_acceptance.toml"
OUT=$ROOT/benchmark/results/job-$SLURM_JOB_ID
"$PYTHON" "$ROOT/benchmark/run_benchmark.py" --root "$ROOT" --profile "$ROOT/production/profile.toml" --julia "$JULIA" --project "$FUZZIFIED_PROJECT" --output "$OUT" --pool 256 --allocated-physical-cores 256 --mode full --pair 0:0 --memory-limit-gib 345
mkdir -p "$OUT/comparisons"
for case in 02_candidate64_forward 03_candidate128_forward 04_candidate256_forward 05_candidate256_reverse 06_candidate128_reverse 07_candidate64_reverse; do
    base=01_baseline64_forward
    [[ $case == *reverse ]] && base=08_baseline64_reverse
    "$JULIA" --startup-file=no --project="$FUZZIFIED_PROJECT" --threads=1 "$ROOT/review/compare_results.jl" "$OUT/$base" "$OUT/$case" "$OUT/comparisons/$case.toml"
done
"$PYTHON" "$ROOT/benchmark/assess.py" "$OUT" "$OUT/comparisons" "$VALIDATION/scientific_acceptance.toml" "$OUT/acceptance.toml" --candidate-code "$ROOT/production/code" --reference-code "$ROOT/reference/production/code" --old-profile "$ROOT/production/profile.baseline.toml"
echo "REAL_N11_PHYSICS_AND_PERFORMANCE_GATES_PASSED $(date -u +%FT%TZ)"
