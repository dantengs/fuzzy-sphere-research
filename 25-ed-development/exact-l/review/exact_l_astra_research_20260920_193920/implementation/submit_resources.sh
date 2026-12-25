#!/bin/bash
set -euo pipefail
base=/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914
root="$base/runs/n8-astra-impl1"
deploy="$base/deployments/n8-astra-impl2"
python3 - "$root/pilot/probe_2600_single_r0/telemetry/resources.json" <<'PY'
import json,sys
assert json.load(open(sys.argv[1]))['exitcode']==0
PY
cd "$root/scheduler"
export EXACT_L_PROBE_N=8 EXACT_L_PROBE_L=0 EXACT_L_PROBE_NEV=12 EXACT_L_PROBE_REPETITIONS=2
export EXACT_L_PROBE_DEPOT="$root/depot"
script="$deploy/cluster_n8/exact_l_resource_probe.sbatch"
args=(--parsable --nodelist=example-node-512-0 --export=ALL)
j8=$(sbatch "${args[@]}" --job-name=exactl-scale8 --cpus-per-task=8 "$script" "$deploy" "$root/scaling")
j16=$(sbatch "${args[@]}" --dependency=afterok:$j8 --job-name=exactl-scale16 --cpus-per-task=16 "$script" "$deploy" "$root/scaling")
j32=$(sbatch "${args[@]}" --dependency=afterok:$j16 --job-name=exactl-scale32 --cpus-per-task=32 "$script" "$deploy" "$root/scaling")
printf 'scale8=%s\nscale16=%s\nscale32=%s\n' "$j8" "$j16" "$j32"
