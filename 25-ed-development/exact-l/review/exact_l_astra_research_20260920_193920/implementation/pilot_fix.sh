#!/bin/bash
set -euo pipefail
base=/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914
root="$base/runs/n8-astra-impl1"
deploy="$base/deployments/n8-astra-impl2"
cp -a "$base/deployments/n8-astra-impl1" "$deploy"
chmod u+w "$deploy/experiments" "$deploy/experiments/exact_l_resource_probe.jl"
cp "$root/exact_l_resource_probe_fix.jl" "$deploy/experiments/exact_l_resource_probe.jl"
chmod -R a-w "$deploy"
cd "$root/scheduler"
export EXACT_L_PROBE_N=6 EXACT_L_PROBE_L=0 EXACT_L_PROBE_NEV=12 EXACT_L_PROBE_REPETITIONS=1
export EXACT_L_PROBE_DEPOT="$root/depot" N8_DEPLOYMENT_ID=n8-astra-impl2
sbatch --parsable --nodelist=example-node-512-0 --job-name=dqcp-pilot2 --export=ALL "$deploy/cluster_n8/exact_l_resource_probe.sbatch" "$deploy" "$root/pilot"
