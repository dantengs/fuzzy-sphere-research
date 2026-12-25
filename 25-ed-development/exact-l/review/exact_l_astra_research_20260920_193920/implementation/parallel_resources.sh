#!/bin/bash
set -euo pipefail
base=/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914
root="$base/runs/n8-astra-impl1"
deploy="$base/deployments/n8-astra-impl3"
scancel 2602 2603
cp -a "$base/deployments/n8-astra-impl2" "$deploy"
chmod u+w "$deploy/experiments" "$deploy/experiments/exact_l_resource_probe.jl"
cp "$root/exact_l_resource_probe_strict.jl" "$deploy/experiments/exact_l_resource_probe.jl"
chmod -R a-w "$deploy"
cd "$root/scheduler"
export EXACT_L_PROBE_N=8 EXACT_L_PROBE_L=0 EXACT_L_PROBE_NEV=12 EXACT_L_PROBE_REPETITIONS=2
export EXACT_L_PROBE_DEPOT="$root/depot" N8_DEPLOYMENT_ID=n8-astra-impl3
script="$deploy/cluster_n8/exact_l_resource_probe.sbatch"
for node in example-node-512-0 example-node-512-1; do
    previous=""
    if [[ "$node" == *-0 ]]; then cores_list="8 16 32"; else cores_list="32 16 8"; fi
    for cores in $cores_list; do
        args=(--parsable --nodelist="$node" --export=ALL --cpus-per-task="$cores" --job-name="dqcp-${node##*-}-${cores}")
        if [[ -n "$previous" ]]; then args+=(--dependency="afterany:$previous"); fi
        job=$(sbatch "${args[@]}" "$script" "$deploy" "$root/parallel_scaling")
        printf '%s cores=%s job=%s\n' "$node" "$cores" "$job"
        previous="$job"
    done
done
