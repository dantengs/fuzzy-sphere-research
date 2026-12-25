#!/bin/bash
set -euo pipefail
base=/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914
deploy="$base/deployments/n8-gemini-gpt-20260920-central-f"
python3 - "$base/runs/n8-central-f/test_2594/telemetry/resources.json" <<'PY'
import json,sys
r=json.load(open(sys.argv[1]))
assert r['exitcode']==0,r
PY
cd "$base/runs/n8-central-f/scheduler"
sbatch --parsable --job-name=n8-f-q11 --exclude=example-node-384-0 "$deploy/cluster_n8/n8_q11_two_stage.sbatch" "$deploy" "$base/baselines/pre_kimi_q11_snapshot_20260920" "$base/runs/n8-central-f/q11"
