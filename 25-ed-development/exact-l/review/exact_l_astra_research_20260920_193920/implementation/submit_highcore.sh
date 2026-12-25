#!/bin/bash
set -euo pipefail

base=/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914
root="$base/runs/n8-astra-impl1"
deploy="$base/deployments/n8-astra-impl3"
out="$root/highcore"
wrapper="$deploy/cluster_n8/exact_l_resource_probe.sbatch"

export EXACT_L_PROBE_N=8 EXACT_L_PROBE_L=0 EXACT_L_PROBE_NEV=12 EXACT_L_PROBE_REPETITIONS=2
export EXACT_L_PROBE_DEPOT="$root/depot" N8_DEPLOYMENT_ID=n8-astra-impl3

nodes=(example-node-384-2 example-node-384-3 example-node-384-4)
cores=(64 128 256)

for node in "${nodes[@]}"; do
    info=$(scontrol show node "$node" -o)
    [[ "$info" == *"CPUAlloc=0"* && "$info" == *"CPUTot=512"* && \
       "$info" == *"CoresPerSocket=128"* && "$info" == *"Sockets=2"* && \
       "$info" == *"ThreadsPerCore=2"* && "$info" =~ State=IDLE([[:space:]]|$) ]] || {
        printf 'node preflight failed: %s\n%s\n' "$node" "$info" >&2
        exit 1
    }
done

mkdir -p -- "$out"
cd "$out"
script="$wrapper"
jobs=()
for i in 0 1 2; do
    node="${nodes[$i]}"
    ncore="${cores[$i]}"
    main=$(sbatch --parsable --nodelist="$node" --export=ALL \
        --cpus-per-task="$ncore" --hint=nomultithread --threads-per-core=1 \
        --job-name="n8-hi${ncore}-${node##*-}" "$script" "$deploy" "$out/$node/high_${ncore}")
    main="${main%%;*}"
    printf '%s cores=%s job=%s output=%s/%s/high_%s\n' "$node" "$ncore" "$main" "$out" "$node" "$ncore"
    jobs+=("$main")

    ref=$(sbatch --parsable --dependency="afterany:$main" --nodelist="$node" --export=ALL \
        --cpus-per-task=8 --hint=nomultithread --threads-per-core=1 \
        --job-name="n8-ref8-${node##*-}" "$script" "$deploy" "$out/$node/ref8_after_${ncore}")
    ref="${ref%%;*}"
    printf '%s reference_cores=8 afterany=%s job=%s output=%s/%s/ref8_after_%s\n' \
        "$node" "$main" "$ref" "$out" "$node" "$ncore"
    jobs+=("$ref")
done

job_list=$(IFS=,; printf '%s' "${jobs[*]}")
printf 'submitted_jobs=%s\n' "$job_list"
squeue -j "$job_list" -o '%i %T %N %C %j'
