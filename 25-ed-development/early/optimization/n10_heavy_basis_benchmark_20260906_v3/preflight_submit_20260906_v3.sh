#!/usr/bin/env bash
set -euo pipefail
mode=test-only; ack=; allowed_nodes=example-node-384-0; probe_job=
for a in "$@"; do case "$a" in
  --mode=*) mode=${a#*=};; --ack=*) ack=${a#*=};; --allowed-nodes=*) allowed_nodes=${a#*=};; --probe-job=*) probe_job=${a#*=};; *) exit 2;;
esac; done
[[ "$mode" == test-only || "$mode" == submit-probe || "$mode" == submit-basis ]] || exit 2
[[ "$allowed_nodes" =~ ^example-node-384-[0-3](,example-node-384-[0-3])*$ && "$allowed_nodes" != *example-node-384-4* ]] || { echo 'invalid explicit AMD whitelist' >&2; exit 2; }
root=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/benchmarks/n10_heavy_basis_benchmark_20260906_v3
control=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/benchmarks/n10_heavy_basis_benchmark_20260906_v3_control
project=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/project
plans=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/results/clusterseu_prod_20260905_dqcp_full_spectrum_cache_v5/plans_v6/nm10
generator="$project/dqcp_analysis/generator_n10_compat_20260905_v8"
[[ -d "$root" && ! -L "$root" ]] || exit 2
bash "$root/verify_package_20260906_v3.sh" --external-receipt="$control/PACKAGE_MANIFEST.receipt"
[[ -f "$project/Project.toml" && ! -L "$project/Project.toml" && -f "$project/Manifest.toml" && ! -L "$project/Manifest.toml" ]] || exit 2
[[ "$(sha256sum "$project/Project.toml"|awk '{print $1}')" == 906491b9a4c59e98a52164d177d81881e83320708455fa296b5aaa621e6d3514 && "$(sha256sum "$project/Manifest.toml"|awk '{print $1}')" == 228112484b05f8c6b640bcd55a760b326263a76f82f3c331d4fae4af5e79a92d ]] || exit 2
(cd "$project" && sha256sum --strict --check dqcp_analysis/dqcp_full_spectrum_kk_deployment_manifest_20260905_v8.sha256 >/dev/null)
(cd "$plans" && sha256sum --strict --check sha256.txt >/dev/null); (cd "$generator" && sha256sum --strict --check sha256.txt >/dev/null)
grep -qx $'task_id\t3' "$root/PROVENANCE.tsv"; grep -qx $'shard_id\tn10_pair_05_06' "$root/PROVENANCE.tsv"
echo "preflight=PASS mode=$mode allowed_nodes=$allowed_nodes"
[[ "$mode" == test-only ]] && exit 0
[[ "$ack" == I_APPROVE_DQCP_N10_HEAVY_BASIS_V3 ]] || { echo 'exact acknowledgement required' >&2; exit 2; }
mkdir -p -m 700 "$control/probes"
if [[ "$mode" == submit-probe ]]; then
  job=$(sbatch --parsable --export=NONE --nodelist="$allowed_nodes" "$root/slurm_cpu1g_probe_20260906_v3.sh")
  printf 'probe=%s\nreceipt=%s/probes/%s/PROBE_PASS.receipt\n' "$job" "$control" "${job%%;*}"
  exit 0
fi
[[ "$probe_job" =~ ^[0-9]+$ ]] || { echo 'submit-basis requires --probe-job=NUMERIC' >&2; exit 2; }
receipt="$control/probes/$probe_job/PROBE_PASS.receipt"
[[ -f "$receipt" && ! -L "$receipt" ]] || { echo 'probe receipt absent; do not queue basis' >&2; exit 2; }
grep -qx 'status=PASS' "$receipt"; grep -qx "slurm_job_id=$probe_job" "$receipt"; grep -Eq '^node=example-node-384-[0-3]$' "$receipt"
node=$(awk -F= '$1=="node" {print $2}' "$receipt"); [[ ",$allowed_nodes," == *",$node,"* ]] || exit 2
sacct -n -X -j "$probe_job" --format=JobIDRaw,State,NodeList | awk -v id="$probe_job" -v node="$node" '$1==id && $2=="COMPLETED" && $3==node {ok=1} END{exit !ok}'
job=$(sbatch --parsable --export=NONE --nodelist="$allowed_nodes" "$root/slurm_single48_basis_20260906_v3.sh")
printf 'basis=%s\nvalidated_probe=%s\n' "$job" "$probe_job"
