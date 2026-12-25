#!/usr/bin/env bash
#SBATCH --job-name=dqcp-n10-v3-probe
#SBATCH --partition=short
#SBATCH --constraint=amd
#SBATCH --nodelist=example-node-384-0
#SBATCH --exclude=example-node-384-4
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
set -euo pipefail
root=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/benchmarks/n10_heavy_basis_benchmark_20260906_v3
dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
[[ "$dir" == "$root" && ! -L "$root" ]] || exit 2
[[ "$(hostname -s)" == example-node-384-0 && "$(lscpu | awk -F: '/Vendor ID/ {gsub(/ /,"",$2);print $2}')" == AuthenticAMD ]] || exit 2
run="$root/probes/${SLURM_JOB_ID:?}"; [[ ! -e "$run" && ! -L "$run" ]] || exit 2; mkdir -p "$root/probes"; mkdir "$run"
julia=/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/runtime/julia-1.10.12/bin/julia; project=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/project; depot=/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot; control=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/benchmarks/n10_heavy_basis_benchmark_20260906_v3_control
[[ -x "$julia" && "$(sha256sum "$project/Project.toml"|awk '{print $1}')" == 906491b9a4c59e98a52164d177d81881e83320708455fa296b5aaa621e6d3514 && "$(sha256sum "$project/Manifest.toml"|awk '{print $1}')" == 228112484b05f8c6b640bcd55a760b326263a76f82f3c331d4fae4af5e79a92d ]] || exit 2
(cd "$project" && sha256sum --strict --check dqcp_analysis/dqcp_full_spectrum_kk_deployment_manifest_20260905_v8.sha256 >/dev/null)
env -i PATH=/usr/bin:/bin JULIA_DEPOT_PATH="$depot" JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 "$julia" --threads=1 --startup-file=no --compiled-modules=no --project="$project" -e 'using FuzzifiED,FuzzifiED_jll,LinearAlgebra; VERSION==v"1.10.12"&&Base.pkgversion(FuzzifiED)==v"1.3.0"&&Base.pkgversion(FuzzifiED_jll)==v"1.2.4+0"&&Threads.nthreads()==1&&BLAS.get_num_threads()==1||error("runtime")' > "$run/runtime.txt"
# A real srun, deliberately held to a zero-GiB guard threshold.  PASS means the
# guard killed the separate process group and Slurm propagated the failure.
setsid srun --ntasks=1 --cpus-per-task=1 --kill-on-bad-exit=1 bash -c 'sleep 60' & target=$!
pgid=$(ps -o pgid= -p "$target" | tr -d ' '); ready="$run/guard.ready"
bash "$dir/cgroup_guard_20260906_v3.sh" --pid="$target" --pgid="$pgid" --ready="$ready" --log="$run/cgroup.tsv" --kill-at-gib=0 & guard=$!
for _ in {1..30}; do [[ -f "$ready" ]] && break; sleep .1; done
[[ -f "$ready" ]] || { kill -TERM -- "-$pgid" 2>/dev/null || true; exit 3; }
trc=0; wait "$target" || trc=$?; grc=0; wait "$guard" || grc=$?
[[ "$grc" == 42 && "$trc" != 0 ]] || { echo "kill propagation failed" >&2; exit 4; }
printf 'dqcp-n10-heavy-basis-benchmark/20260906-v3\n' > "$run/PROBE_KILL_PROPAGATION_PASS"
mkdir -p -m 700 "$control/probes/${SLURM_JOB_ID}"; { echo status=PASS; echo slurm_job_id="$SLURM_JOB_ID"; echo node="$(hostname -s)"; echo runtime_sha256="$(sha256sum "$run/runtime.txt"|awk '{print $1}')"; echo cgroup_sha256="$(sha256sum "$run/cgroup.tsv"|awk '{print $1}')"; } > "$control/probes/${SLURM_JOB_ID}/PROBE_PASS.receipt.tmp"; mv "$control/probes/${SLURM_JOB_ID}/PROBE_PASS.receipt.tmp" "$control/probes/${SLURM_JOB_ID}/PROBE_PASS.receipt"
