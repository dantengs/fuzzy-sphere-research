#!/bin/bash
set -euo pipefail
source /nfs/work/researcher/Zhou005_N11Complete_20261010/deploy/environment.sh
PROFILE=$ROOT/production/profile.toml
"$PYTHON" "$ROOT/deploy/pin_stable_package.py" "$ROOT" --output "$ROOT/receipts/production-package-${SLURM_JOB_ID}.json"
"$PYTHON" "$ROOT/deploy/preflight_production.py" "$ROOT" --job-id "$SLURM_JOB_ID"
stage() {
    local name=$1
    shift
    echo "BEGIN_STAGE $name UTC=$(date -u +%FT%TZ)"
    /usr/bin/time -v -o "$ROOT/telemetry/job-${SLURM_JOB_ID}/${name}.time.txt" "$@"
    echo "END_STAGE $name UTC=$(date -u +%FT%TZ)"
}
julia_stage() {
    local name=$1
    shift
    stage "$name" "$PYTHON" "$ROOT/deploy/physical_affinity.py" 256 "$JULIA" \
      --startup-file=no --project="$ROOT/FuzzifiED.jl" --threads=256 "$@"
}
# Sequential pair ownership keeps the single-node memory bound meaningful.
# Each target window is extended until its energy frontier, not a fixed state count.
for pair in '0 0' '0 1' '0 2' '1 1' '1 2' '2 2'; do
    read -r A B <<< "$pair"
    julia_stage "s${A}_s${B}_targets" "$ROOT/production/code/extend_targets.jl" "$PROFILE" "$A" "$B"
    julia_stage "s${A}_s${B}_KK" "$ROOT/production/code/run_kk.jl" "$PROFILE" "$A" "$B"
done
stage independent_export "$JULIA" --startup-file=no --threads=1 "$ROOT/audit/export_new_kk.jl" \
  "$PROFILE" "$ROOT/audit/new_kk_export.json"
stage independent_KK_audit "$PYTHON" "$ROOT/audit/audit_new.py" \
  "$ROOT/audit/new_kk_export.json" "$ROOT/audit/new_results" \
  --profile "$PROFILE" --code "$ROOT/production/code" --legacy "$ROOT/audit/results_final"
stage high_OPE_identity "$PYTHON" "$ROOT/ope/run_postprocess.py" \
  --kk "$ROOT/audit/new_results" --atlas "$ATLAS" --anchors "$ROOT/inputs/anchors" \
  --output "$ROOT/results/full_N11"
echo "N11_FULL_SAVED_SOURCE_KK_AND_HIGH_OPE_PIPELINE_COMPLETE job=$SLURM_JOB_ID UTC=$(date -u +%FT%TZ)"
