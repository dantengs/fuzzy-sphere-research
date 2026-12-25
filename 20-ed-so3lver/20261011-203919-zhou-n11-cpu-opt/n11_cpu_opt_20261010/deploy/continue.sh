#!/bin/bash
set -euo pipefail
source /nfs/work/researcher/Zhou005_N11CPUOpt_20261010/deploy/environment.sh
BENCHMARK_JOB=$1
PROFILE=$ROOT/production/profile.continuation-${SLURM_JOB_ID}.toml
"$PYTHON" "$ROOT/deploy/continue_gate.py" prepare "$BENCHMARK_JOB" "$PROFILE"
julia_stage() {
    "$PYTHON" "$ROOT/deploy/production_affinity.py" "$JULIA" --startup-file=no --project="$FUZZIFIED_PROJECT" --threads=256 "$@"
}
OLD=/nfs/work/researcher/Zhou005_N11Complete_20261010
# First authentication/import while 3264 is retained. A failed import prevents
# cancellation. Retake all completed checkpoints after whole-job cleanup.
for phase in preliminary final; do
    julia_stage "$ROOT/migration/import_checkpoints.jl" "$PROFILE" "$ROOT/production/profile.baseline.toml" "$ROOT/reference/production/code" "$OLD/production/results"
    if [[ $phase == preliminary ]]; then
        "$PYTHON" "$ROOT/deploy/continue_gate.py" stop "$BENCHMARK_JOB" "$PROFILE"
    fi
done
for pair in '0 0' '0 1' '0 2' '1 1' '1 2' '2 2'; do
    read -r A B <<< "$pair"
    julia_stage "$ROOT/production/code/pair_runner.jl" "$PROFILE" "$A" "$B"
done
"$JULIA" --startup-file=no --threads=1 "$ROOT/audit/export_new_kk.jl" "$PROFILE" "$ROOT/audit/full_export-${SLURM_JOB_ID}.json"
"$PYTHON" "$ROOT/audit/audit_new.py" "$ROOT/audit/full_export-${SLURM_JOB_ID}.json" "$ROOT/audit/full_results-${SLURM_JOB_ID}" --profile "$PROFILE" --code "$ROOT/production/code" --legacy "$OLD/audit/results_final" --acceptance "$ROOT/benchmark/results/job-$BENCHMARK_JOB/acceptance.toml"
"$PYTHON" "$ROOT/ope/run_postprocess.py" --kk "$ROOT/audit/full_results-${SLURM_JOB_ID}" --atlas /nfs/work/researcher/ZhouOPE_N11FullAtlas_20260924/results --anchors "$OLD/inputs/anchors" --output "$ROOT/results/full_N11-${SLURM_JOB_ID}"
echo "N11_CHECKPOINT_CONTINUATION_AND_HIGH_OPE_COMPLETE $(date -u +%FT%TZ)"
