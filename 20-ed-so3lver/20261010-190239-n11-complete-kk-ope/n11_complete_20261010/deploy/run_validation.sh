#!/bin/bash
set -euo pipefail
source /nfs/work/researcher/Zhou005_N11Complete_20261010/deploy/environment.sh
export FUZZIFIED_PROJECT=$ROOT/FuzzifiED.jl
export LOWN_N4_SOURCE=/nfs/work/researcher/ZhouN12KKOPE_20261002/smoke/integer_n4
export LOWN_N6_SOURCE=/nfs/work/researcher/Zhou005_N12Gstar_20261008/smoke/integer_N6
export SMOKE_ROOT=$ROOT/smoke/job-${SLURM_JOB_ID}
mkdir -p "$SMOKE_ROOT"
"$PYTHON" "$ROOT/deploy/pin_stable_package.py" "$ROOT" --output "$SMOKE_ROOT/stable_package.json"
"$PYTHON" "$ROOT/deploy/monitor_tests.py" -v > "$SMOKE_ROOT/monitor-tests.log" 2>&1
bash "$ROOT/production/tests/smoke.sh"
echo "N11_ON_NODE_VALIDATION_COMPLETE job=$SLURM_JOB_ID UTC=$(date -u +%FT%TZ)"
