#!/usr/bin/env bash
#SBATCH --job-name=o5_n10fine_00p_retry
#SBATCH --partition=7day
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=48
#SBATCH --threads-per-core=1
#SBATCH --exclusive
#SBATCH --time=7-00:00:00
#SBATCH --no-requeue
#SBATCH --nice=1000
# SNAPSHOT FRESH_ROOT DEPLOYMENT CONTROL AUTHORITY
set -euo pipefail
[[ $# == 5 ]]
shared=/scratch/researcher/fuzzy_sphere_o5_paper_scale_20260829
snapshot=$(realpath -e -- "$1"); run_root=$2; deployment=$(realpath -e -- "$3"); control=$(realpath -e -- "$4"); authority=$(realpath -e -- "$5")
run_parent="$shared/results/fitzpatrick_continuation_20260904"; expected_node=xeon8488c-1536-0; allocated_bytes=$((768*1024*1024*1024))
[[ "$snapshot" == "$shared/versions/fitz_f7e1013" && -f "$snapshot/snapshot.sha256" && -f "$snapshot/COMMIT" ]]
[[ "$deployment" =~ ^$shared/versions/fitz_f7e1013_n10retry_[0-9a-f]{16}$ && ! -L "$deployment" && -f "$deployment/operations.sha256" ]]
[[ "$control" =~ ^$run_parent/n10retry_fine00p_f7e1013_[0-9a-f]{16}_control$ && ! -L "$control" ]]
[[ "$(realpath -e -- "$(dirname -- "$run_root")")" == "$run_parent" && "$run_root" =~ ^$run_parent/n10fine_f7e1013_retry_[0-9a-f]{16}_00p$ && ! -e "$run_root" && ! -L "$run_root" ]]
[[ "${SLURM_JOB_PARTITION:-}" == 7day && "${SLURM_CPUS_PER_TASK:-0}" -eq 48 && "${SLURM_MEM_PER_NODE:-0}" -eq 786432 ]]
[[ "${SLURM_JOB_NUM_NODES:-0}" -eq 1 && "${SLURM_NTASKS:-0}" -eq 1 && -z "${SLURM_ARRAY_JOB_ID:-}" && -z "${SLURM_JOB_DEPENDENCY:-}" ]]
[[ "$(hostname -s)" == "$expected_node" ]]
! env | cut -d= -f1 | grep -Eq '^(SBATCH_|FITZPATRICK_SHIM|FUZZIFIED_VEC_KERNEL|FUZZIFIED_OPT|O5_OPTIMIZATION_SHIM|LD_PRELOAD)$'
available_bytes=$(df -B1 --output=avail "$run_parent" | tail -n 1 | tr -cd '0-9')
[[ "$available_bytes" =~ ^[0-9]+$ && "$available_bytes" -ge 1319413953331 ]]

mkdir -- "$run_root"; phase=source-verification
finish() { rc=$?; trap - EXIT; if [[ -n "${job_cgroup:-}" && -d "$job_cgroup" && ! -f "$run_root/cgroup_after.meta" ]]; then capture_cgroup "$run_root/cgroup_after.meta" "${task_affinity:-}" || true; fi; printf 'exit_code=%s\nlast_phase=%s\nphysical_accepted=false\n' "$rc" "$phase" > "$run_root/exit.meta.tmp"; date -u +finished_utc=%Y-%m-%dT%H:%M:%SZ >> "$run_root/exit.meta.tmp"; mv -T "$run_root/exit.meta.tmp" "$run_root/exit.meta"; exit "$rc"; }
trap finish EXIT
trap 'exit 143' TERM
trap 'exit 130' INT
sha256sum --strict -c "$snapshot/snapshot.sha256" > "$run_root/source_verification.log"; (cd "$deployment" && sha256sum --strict -c operations.sha256) > "$run_root/deployment_verification.log"
# Batch Python is known to exist (job1095 reached authority verification).
# Freeze every child executable and explicitly export the batch environment to
# each step; sbatch itself remains --export=NONE in the submitter.
python_executable=$(realpath -e -- "$(command -v python3)")
[[ "$python_executable" == /usr/bin/python3.9 && -x "$python_executable" && -f "$python_executable" && ! -L "$python_executable" ]]
authority_result=$("$python_executable" -B "$deployment/fitzpatrick_n10_retry_contract.py" "$authority" "$run_root" "$SLURM_JOB_ID" "$snapshot" "$deployment" "$control"); printf '%s\n' "$authority_result" > "$run_root/authority_verification.log"; authority_sha256=$("$python_executable" -c 'import json,sys; print(json.load(sys.stdin)["authority_sha256"])' <<< "$authority_result")
source /etc/profile.d/modules.sh; module purge; module load julia/1.11.7; julia_executable=$(realpath -e -- "$(command -v julia)"); [[ "$julia_executable" == /opt/hpc/software/julia/1.11.7/bin/julia && -x "$julia_executable" && -f "$julia_executable" && ! -L "$julia_executable" ]]; julia_version=$("$julia_executable" --version); [[ "$julia_version" == 'julia version 1.11.7' ]]
project="$snapshot/dqcp_reproduction"; worker="$project/o5_run/o5_fitzpatrick_generator.jl"; monitor="$deployment/measure_n67_process.py"; identity_gate="$project/o5_run/verify_fitzpatrick_cache_identity.jl"
export JULIA_DEPOT_PATH="$shared/depot" JULIA_NUM_THREADS=1 JULIA_PKG_PRECOMPILE_AUTO=0 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 OMP_NUM_THREADS=48 OMP_DYNAMIC=FALSE OMP_PROC_BIND=spread OMP_PLACES=threads OMP_WAIT_POLICY=PASSIVE
resolve_job_cgroup() { local relative candidate; relative=$(awk -F: '$1=="0" {print $3}' /proc/self/cgroup); [[ "$relative" == /* ]]; candidate="/sys/fs/cgroup$relative"; while [[ "${candidate%/*}" != */slurmstepd.scope ]]; do [[ "$candidate" != /sys/fs/cgroup && "$candidate" != / ]] || return 1; candidate=${candidate%/*}; done; [[ -d "$candidate" ]]; printf '%s' "$candidate"; }
job_cgroup=$(resolve_job_cgroup)
capture_cgroup() { out=$1; allowed=$2; { printf 'captured_utc=%s\ncgroup_path=%s\ntask.cpus_allowed_list=%s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)" "$job_cgroup" "$allowed"; for k in memory.current memory.peak memory.max memory.swap.current memory.swap.peak cpuset.cpus.effective cpuset.mems.effective; do printf '%s=%s\n' "$k" "$(< "$job_cgroup/$k")"; done; for k in max oom oom_kill oom_group_kill; do printf 'memory.events.%s=%s\n' "$k" "$(awk -v k="$k" '$1==k{print $2}' "$job_cgroup/memory.events")"; done; if [[ -r "$job_cgroup/memory.pressure" ]]; then printf 'memory.pressure.available=true\n'; for k in some full; do printf 'memory.pressure.%s_total=%s\n' "$k" "$(awk -v k="$k" '$1==k{for(i=1;i<=NF;i++)if($i~/^total=/){sub(/^total=/,"",$i);print $i}}' "$job_cgroup/memory.pressure")"; done; else printf 'memory.pressure.available=false\nmemory.pressure.some_total=unavailable\nmemory.pressure.full_total=unavailable\n'; fi; } > "$out.tmp"; mv -T "$out.tmp" "$out"; }
# Canonical Bash is pinned rather than searched: this is the one shell used in
# the export-none affinity task.  The command body is Bash built-ins only.
task_shell=$(realpath -e -- /usr/bin/bash)
[[ "$task_shell" == /usr/bin/bash && -x "$task_shell" && -f "$task_shell" && ! -L /usr/bin/bash ]]
task_affinity=$(srun --export=ALL --ntasks=1 --cpus-per-task=48 --cpu-bind=verbose,threads --mem-bind=verbose,local "$task_shell" -c 'while IFS=: read -r key value; do if [[ "$key" == Cpus_allowed_list ]]; then printf "%s\n" "$value"; break; fi; done < /proc/self/status'); [[ -n "$task_affinity" ]]; capture_cgroup "$run_root/cgroup_before.meta" "$task_affinity"; scontrol show job -o "$SLURM_JOB_ID" > "$run_root/effective_job.scontrol"; "$python_executable" -B "$deployment/validate_fitzpatrick_n10_fine00p_retry_scontrol.py" "$run_root/effective_job.scontrol" "$snapshot" "$deployment" "$control" "$run_root" --released > "$run_root/runtime_scontrol_gate.log"; lscpu -e=CPU,CORE,SOCKET,NODE,ONLINE > "$run_root/topology_before.log"; export N67_JOB_CGROUP="$job_cgroup" N67_RESOURCE_SAMPLE_OUT="$run_root/cgroup_sample.meta"
operations_sha256=$(sha256sum "$deployment/operations.sha256" | awk '{print $1}')
effective_scontrol_sha256=$(sha256sum "$control/effective_held.scontrol" | awk '{print $1}')
runtime_scontrol_sha256=$(sha256sum "$run_root/effective_job.scontrol" | awk '{print $1}')
runtime_scontrol_gate_sha256=$(sha256sum "$run_root/runtime_scontrol_gate.log" | awk '{print $1}')
{ printf 'job_id=%s\nnode=%s\ncohort=fine\nsector=00p\nsnapshot=%s\ndeployment=%s\ncontrol=%s\nauthority_sha256=%s\ndeployment_operations_sha256=%s\neffective_scontrol_sha256=%s\nruntime_scontrol_sha256=%s\nruntime_scontrol_gate_sha256=%s\nnumerical_params_sha256=6b48ae2fe0596fa04459e5f42c2ee83233942d2be13fcada611d44d66e2af046\njulia_executable=%s\njulia_version=%s\nsource_nstates=64\ntarget_nstates=64\nanchor_nstates=128\nsector_nstates=64\ncores=48\nnative_threads=48\nallocated_memory_bytes=%s\noptimization_shim=forbidden\nphysical_accepted=false\n' "$SLURM_JOB_ID" "$(hostname -s)" "$snapshot" "$deployment" "$control" "$authority_sha256" "$operations_sha256" "$effective_scontrol_sha256" "$runtime_scontrol_sha256" "$runtime_scontrol_gate_sha256" "$julia_executable" "$julia_version" "$allocated_bytes"; } > "$run_root/launch.meta"
phase=runtime-preflight; srun --export=ALL --ntasks=1 --cpus-per-task=48 --cpu-bind=verbose,threads --mem-bind=verbose,local "$julia_executable" --compiled-modules=no --startup-file=no --threads=1 --project="$project" -e 'using FuzzifiED; @assert VERSION==v"1.11.7"; @assert Base.pkgversion(FuzzifiED)==v"1.3.0"' > "$run_root/julia_runtime_preflight.log" 2>&1
phase=n10-fine-sector-00p; srun --export=ALL --ntasks=1 --cpus-per-task=48 --cpu-bind=verbose,threads --mem-bind=verbose,local "$python_executable" -B "$monitor" "$julia_executable" --compiled-modules=no --startup-file=no --threads=1 --project="$project" "$worker" --nms=10 --u1=0.197 --h1=-0.0985 --nstates=64 --target-nstates=64 --anchor-nstates=128 --scale=current --scalar-delta-max=4.2 --eig-tol=1e-8 --ncv=0 --num-th=48 --cache-dir="$run_root/cache" --outdir="$run_root/sector" --stage=sectors --sector-select=00p > "$run_root/sector.log" 2>&1
phase=n10-fine-sector-00p-validation; "$python_executable" -B "$deployment/check_fitzpatrick_n10_fine_sector.py" "$run_root" fine 00p "$snapshot" --output "$run_root/fine_sector_gate.json" > "$run_root/fine_sector_gate.log"; phase=n10-fine-sector-00p-canonical-identity; caches=("$run_root"/cache/*.fitzec); [[ "${#caches[@]}" == 1 ]]; "$julia_executable" --compiled-modules=no --startup-file=no --threads=1 --project="$project" "$identity_gate" "${caches[0]}" > "$run_root/identity_gate.log"; capture_cgroup "$run_root/cgroup_after.meta" "$task_affinity"; phase=n10-fine-sector-00p-resource-gate; "$python_executable" -B "$deployment/check_fitzpatrick_n10_fine00p_retry_resources.py" "$run_root" --output "$run_root/retry_resource_gate.json" > "$run_root/retry_resource_gate.log"; phase=n10-fine-sector-00p-completed
