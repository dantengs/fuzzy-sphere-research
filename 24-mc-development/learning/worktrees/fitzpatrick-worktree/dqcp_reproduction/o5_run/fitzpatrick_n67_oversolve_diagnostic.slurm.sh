#!/usr/bin/env bash
# One fresh 00m-only oversolve diagnostic.  No merge and no point stage.
# Usage: SNAPSHOT OVERSOLVE_OPERATIONS FRESH_ROOT N(6|7) CORES(24|48) NSTATES(112|128)
set -Eeuo pipefail
case $# in
  6) [[ "$3" != compare && "$3" != index ]] || exit 2;;
  10) [[ "$3" == compare ]] || exit 2;;
  5) [[ "$3" == index ]] || exit 2;;
  *) exit 2;;
esac
snapshot=$(realpath -e -- "$1")
operations=$(realpath -e -- "$2")

shared=/scratch/researcher/fuzzy_sphere_o5_paper_scale_20260829
run_parent="$shared/results/fitzpatrick_continuation_20260904"
source /etc/profile.d/modules.sh
module purge
module load julia/1.11.7
command -v julia
[[ "$(command -v julia)" == "/opt/hpc/software/julia/1.11.7/bin/julia" ]]
[[ "$(julia --startup-file=no --version)" == "julia version 1.11.7" ]]
[[ "$snapshot" == "$shared/versions/fitz_f7e1013" ]]
[[ "$(dirname -- "$operations")" == "$shared/versions" ]]
[[ "${operations##*/}" =~ ^fitz_f7e1013_n67over_[0-9a-f]{16}$ ]]
[[ -f "$operations/n67_oversolve_diagnostic_operations.sha256" ]]
[[ "$(hostname -s)" != example-node-384-4 ]]
[[ -z "${SLURM_ARRAY_JOB_ID:-}" && -z "${SLURM_ARRAY_TASK_ID:-}" ]]
export JULIA_DEPOT_PATH="$shared/depot" JULIA_NUM_THREADS=1 JULIA_PKG_PRECOMPILE_AUTO=0
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1

# Comparisons are distinct read-only jobs.  Their explicit state-count
# arguments select the comparator's same-depth or bounded oversolve-tail mode.
if [[ "$3" == compare ]]; then
  [[ $# == 10 ]]
  compare_root=$4; nm=$5; edge=$6; reference_root=$7; reference_states=$8; candidate_root=$9; candidate_states=${10}
  [[ "$nm" == 6 || "$nm" == 7 ]]
  [[ "$reference_states" =~ ^(112|128)$ && "$candidate_states" =~ ^(112|128)$ ]]
  [[ "$edge" =~ ^(c24s112-c48s112|c24s128-c48s128|c24s112-c24s128|c48s112-c48s128)$ ]]
  case "$edge" in
    c24s112-c48s112) reference_core=24; expected_reference_states=112; candidate_core=48; expected_candidate_states=112;;
    c24s128-c48s128) reference_core=24; expected_reference_states=128; candidate_core=48; expected_candidate_states=128;;
    c24s112-c24s128) reference_core=24; expected_reference_states=112; candidate_core=24; expected_candidate_states=128;;
    c48s112-c48s128) reference_core=48; expected_reference_states=112; candidate_core=48; expected_candidate_states=128;;
  esac
  [[ "$reference_states" -eq "$expected_reference_states" && "$candidate_states" -eq "$expected_candidate_states" ]]
  [[ "${reference_root##*/}" =~ ^n67over_[a-z0-9][a-z0-9._-]{5,48}_n${nm}_00m_c${reference_core}_s${reference_states}$ ]]
  [[ "${candidate_root##*/}" =~ ^n67over_[a-z0-9][a-z0-9._-]{5,48}_n${nm}_00m_c${candidate_core}_s${candidate_states}$ ]]
  [[ "${SLURM_CPUS_PER_TASK:-0}" -eq 2 && "${SLURM_MEM_PER_NODE:-0}" -eq 4096 && "${SLURM_JOB_NUM_NODES:-0}" -eq 1 ]]
  [[ "$(realpath -e -- "$(dirname -- "$compare_root")")" == "$run_parent" && ! -e "$compare_root" && ! -L "$compare_root" ]]
  [[ "${compare_root##*/}" =~ ^n67over_[a-z0-9][a-z0-9._-]{5,48}_n[67]_cmp_[a-z0-9-]+$ ]]
  [[ -d "$reference_root/cache" && ! -L "$reference_root/cache" && -d "$candidate_root/cache" && ! -L "$candidate_root/cache" ]]
  mkdir -- "$compare_root"
  phase=source-verification
  finish_compare() { local rc=$?; trap - EXIT; { printf 'exit_code=%s\nlast_phase=%s\nrole=compare\ndiagnostic_only=true\nphysical_accepted=false\noptimization_approved=false\n' "$rc" "$phase"; date -u +finished_utc=%Y-%m-%dT%H:%M:%SZ; } > "$compare_root/exit.meta.tmp"; mv -T -- "$compare_root/exit.meta.tmp" "$compare_root/exit.meta"; exit "$rc"; }
  trap finish_compare EXIT
  (cd -- "$snapshot" && sha256sum --strict -c snapshot.sha256) > "$compare_root/source_verification.log"
  (cd -- "$operations" && sha256sum --strict -c n67_oversolve_diagnostic_operations.sha256) > "$compare_root/operations_verification.log"
  scontrol show job -o "$SLURM_JOB_ID" > "$compare_root/effective_job.scontrol"
  printf 'nm=%s\nedge=%s\nreference_root=%s\nreference_nstates=%s\ncandidate_root=%s\ncandidate_nstates=%s\ndiagnostic_only=true\nphysical_accepted=false\noptimization_approved=false\n' "$nm" "$edge" "$reference_root" "$reference_states" "$candidate_root" "$candidate_states" > "$compare_root/launch.meta"
  phase=subspace-compare
  comparator="$operations/compare_fitzpatrick_n67_cache_subspaces.jl"
  [[ -f "$comparator" && ! -L "$comparator" ]]
  srun --ntasks=1 --cpus-per-task=2 --cpu-bind=verbose,threads --mem-bind=verbose,local julia --compiled-modules=no --startup-file=no --threads=1 --project="$snapshot/dqcp_reproduction" "$comparator" "$reference_root/cache" "$candidate_root/cache" "$nm" "$compare_root/subspace.toml" "$reference_states" "$candidate_states" > "$compare_root/comparator.log" 2>&1
  phase=comparison-receipt
  PYTHONPATH="$operations" python3 -B - "$compare_root" "$nm" "$edge" "$reference_states" "$candidate_states" <<'PY' > "$compare_root/comparison_receipt.json.tmp"
import hashlib,json,pathlib,sys
from parse_n67_toml import top_level
root,nm,edge=pathlib.Path(sys.argv[1]),int(sys.argv[2]),sys.argv[3]
reference_states,candidate_states=map(int,sys.argv[4:6])
report=root/'subspace.toml'; marker=pathlib.Path(str(report)+'.complete.sha256')
assert report.is_file() and not report.is_symlink() and marker.is_file() and not marker.is_symlink()
digest=hashlib.sha256(report.read_bytes()).hexdigest(); assert marker.read_text(encoding='ascii').strip()==digest
row=top_level(report.read_text(encoding='utf-8'))
assert row.get('passed') is True and row.get('subspace_passed') is True
assert row.get('nm')==nm and row.get('sector')=='00m' and row.get('physical_accepted') is False
assert row.get('reference_state_count_expected')==reference_states
assert row.get('candidate_state_count_expected')==candidate_states
assert row.get('canonical_num_th')==1 and row.get('energy_cluster_tolerance')==1e-9
assert row.get('principal_sine_tolerance')==1e-6
print(json.dumps({'schema':1,'comparison_passed':True,'nm':nm,'edge':edge,
 'reference_nstates':reference_states,'candidate_nstates':candidate_states,
 'report_sha256':digest,'diagnostic_only':True,'physical_accepted':False,
 'optimization_approved':False},sort_keys=True,indent=2))
PY
  mv -T -- "$compare_root/comparison_receipt.json.tmp" "$compare_root/comparison_receipt.json"
  sha256sum -- "$compare_root/comparison_receipt.json" | awk '{print $1}' > "$compare_root/comparison_receipt.json.complete.sha256.tmp"
  mv -T -- "$compare_root/comparison_receipt.json.complete.sha256.tmp" "$compare_root/comparison_receipt.json.complete.sha256"
  phase=comparison-completed
  exit 0
fi

if [[ "$3" == index ]]; then
  [[ $# == 5 ]]
  [[ "${SLURM_CPUS_PER_TASK:-0}" -eq 2 && "${SLURM_MEM_PER_NODE:-0}" -eq 4096 && "${SLURM_JOB_NUM_NODES:-0}" -eq 1 && "${SLURM_NTASKS:-0}" -eq 1 ]]
  index_root=$4; control=$(realpath -e -- "$5")
  [[ "$(realpath -e -- "$(dirname -- "$index_root")")" == "$run_parent" && ! -e "$index_root" && ! -L "$index_root" && -f "$control/plan.json" ]]
  [[ "${index_root##*/}" =~ ^n67over_[a-z0-9][a-z0-9._-]{5,48}_index$ ]]
  mkdir -- "$index_root"
  phase=source-verification
  finish_index() { local rc=$?; trap - EXIT; { printf 'exit_code=%s\nlast_phase=%s\nrole=index\ndiagnostic_only=true\nphysical_accepted=false\noptimization_approved=false\n' "$rc" "$phase"; date -u +finished_utc=%Y-%m-%dT%H:%M:%SZ; } > "$index_root/exit.meta.tmp"; mv -T -- "$index_root/exit.meta.tmp" "$index_root/exit.meta"; exit "$rc"; }
  trap finish_index EXIT
  (cd -- "$snapshot" && sha256sum --strict -c snapshot.sha256) > "$index_root/source_verification.log"
  (cd -- "$operations" && sha256sum --strict -c n67_oversolve_diagnostic_operations.sha256) > "$index_root/operations_verification.log"
  phase=all-comparison-index
  python3 -B - "$control/plan.json" "$index_root/diagnostic_index.json" <<'PY'
import hashlib,json,pathlib,sys
plan_path,out=map(pathlib.Path,sys.argv[1:]); plan=json.loads(plan_path.read_text(encoding='utf-8'))
items=[x for x in plan['jobs'] if x['role']=='subspace-compare']; assert len(items)==8
rows=[]
for item in items:
    path=pathlib.Path(item['root'])/'comparison_receipt.json'; marker=pathlib.Path(str(path)+'.complete.sha256'); assert path.is_file() and not path.is_symlink() and marker.is_file() and not marker.is_symlink() and marker.read_text(encoding='ascii').strip()==hashlib.sha256(path.read_bytes()).hexdigest()
    row=json.loads(path.read_text(encoding='utf-8')); assert row.get('comparison_passed') is True and row.get('diagnostic_only') is True and row.get('physical_accepted') is False and row.get('optimization_approved') is False
    assert row['nm']==item['nm'] and row['edge']==item['edge']; rows.append({'id':item['id'],'nm':item['nm'],'edge':item['edge'],'receipt_sha256':hashlib.sha256(path.read_bytes()).hexdigest()})
temporary=pathlib.Path(str(out)+'.tmp'); temporary.write_text(json.dumps({'schema':1,'diagnostic_index_passed':True,'comparison_count':len(rows),'comparisons':rows,'diagnostic_only':True,'physical_accepted':False,'optimization_approved':False},sort_keys=True,indent=2)+chr(10),encoding='utf-8'); temporary.replace(out)
PY
  sha256sum -- "$index_root/diagnostic_index.json" | awk '{print $1}' > "$index_root/diagnostic_index.json.complete.sha256.tmp"
  mv -T -- "$index_root/diagnostic_index.json.complete.sha256.tmp" "$index_root/diagnostic_index.json.complete.sha256"
  phase=index-completed
  exit 0
fi

run_root=$3
nm=$4
cores=$5
nstates=$6
[[ "$nm" == 6 || "$nm" == 7 ]]
[[ "$cores" == 24 || "$cores" == 48 ]]
[[ "$nstates" == 112 || "$nstates" == 128 ]]
[[ "${SLURM_CPUS_PER_TASK:-0}" -eq "$cores" && "${SLURM_JOB_NUM_NODES:-0}" -eq 1 && "${SLURM_NTASKS:-0}" -eq 1 ]]
[[ "${SLURM_MEM_PER_NODE:-0}" -eq 32768 ]]
[[ -z "${SLURM_ARRAY_JOB_ID:-}" && -z "${SLURM_ARRAY_TASK_ID:-}" ]]
[[ -z "${SLURM_THREADS_PER_CORE:-}" || "${SLURM_THREADS_PER_CORE}" -eq 1 ]]
[[ "$(hostname -s)" != example-node-384-4 ]]
[[ "$(realpath -e -- "$(dirname -- "$run_root")")" == "$run_parent" ]]
[[ "${run_root##*/}" =~ ^n67over_[a-z0-9][a-z0-9._-]{5,48}_n[67]_00m_c(24|48)_s(112|128)$ ]]
[[ ! -e "$run_root" && ! -L "$run_root" ]]

mkdir -- "$run_root"
phase=source-verification
finish() {
  local rc=$?
  trap - EXIT
  {
    printf 'exit_code=%s\nlast_phase=%s\ndiagnostic_only=true\nphysical_accepted=false\noptimization_approved=false\n' "$rc" "$phase"
    date -u +finished_utc=%Y-%m-%dT%H:%M:%SZ
  } > "$run_root/exit.meta.tmp"
  mv -T -- "$run_root/exit.meta.tmp" "$run_root/exit.meta"
  exit "$rc"
}
trap finish EXIT

cd -- "$snapshot"
sha256sum --strict -c snapshot.sha256 > "$run_root/source_verification.log"
(cd -- "$operations" && sha256sum --strict -c n67_oversolve_diagnostic_operations.sha256) > "$run_root/operations_verification.log"

project="$snapshot/dqcp_reproduction"
worker="$project/o5_run/o5_fitzpatrick_generator.jl"
monitor="$operations/measure_n67_process.py"
gate="$operations/check_fitzpatrick_n67_oversolve_shard.py"
resource_gate="$operations/check_fitzpatrick_n67_resources.py"
for required in "$worker" "$monitor" "$gate" "$resource_gate"; do [[ -f "$required" && ! -L "$required" ]]; done
export OMP_NUM_THREADS="$cores" OMP_DYNAMIC=FALSE OMP_PROC_BIND=spread OMP_PLACES=threads OMP_WAIT_POLICY=PASSIVE
{
  printf 'job_id=%s\nnode=%s\nsnapshot=%s\noperations=%s\nrun_root=%s\n' "$SLURM_JOB_ID" "$(hostname -s)" "$snapshot" "$operations" "$run_root"
  printf 'nm=%s\nmode=sector:00m\nsector=00m\ncores=%s\nnstates=48\ntarget_nstates=48\nanchor_nstates=%s\nallocated_memory_bytes=34359738368\n' "$nm" "$cores" "$nstates"
  printf 'u1=0.197\nh1=-0.0985\nscale=current\nscalar_delta_max=4.2\neig_tol=1e-8\nncv=0\n'
  printf 'native_threads=%s\njulia_threads=1\ndiagnostic_only=true\nphysical_accepted=false\noptimization_approved=false\n' "$cores"
  printf 'commit=%s\n' "$(< "$snapshot/COMMIT")"
  date -u +started_utc=%Y-%m-%dT%H:%M:%SZ
} > "$run_root/launch.meta"
scontrol show job -o "$SLURM_JOB_ID" > "$run_root/effective_job.scontrol"
findmnt -T "$run_root" -no FSTYPE,SOURCE,TARGET,OPTIONS > "$run_root/nfs_lane.meta"

resolve_job_cgroup() {
  local relative candidate
  relative=$(awk -F: '$1 == "0" {print $3}' /proc/self/cgroup)
  [[ -n "$relative" && "$relative" == /* ]]
  candidate="/sys/fs/cgroup$relative"
  while [[ "${candidate%/*}" != */slurmstepd.scope ]]; do
    [[ "$candidate" != /sys/fs/cgroup && "$candidate" != / ]] || return 1
    candidate=${candidate%/*}
  done
  [[ -d "$candidate" ]]
  printf '%s' "$candidate"
}
capture_cgroup() {
  local output=$1 sample=${2:--} key value event_kind pressure_kind allowed
  allowed=${task_affinity:-}
  if [[ "$sample" != - && -f "$sample" ]]; then allowed=$(awk -F= '$1 == "task.cpus_allowed_list" {print $2}' "$sample"); fi
  [[ -n "$allowed" ]]
  {
    printf 'captured_utc=%s\ncgroup_path=%s\ntask.cpus_allowed_list=%s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)" "$job_cgroup" "$allowed"
    for key in memory.current memory.peak memory.max memory.swap.current memory.swap.peak; do
      [[ -r "$job_cgroup/$key" ]]; value=$(< "$job_cgroup/$key"); [[ "$value" =~ ^[0-9]+$ || "$value" == max ]]; printf '%s=%s\n' "$key" "$value"
    done
    for event_kind in low high max oom oom_kill oom_group_kill; do
      value=$(awk -v key="$event_kind" '$1 == key {print $2}' "$job_cgroup/memory.events"); [[ "$value" =~ ^[0-9]+$ ]]; printf 'memory.events.%s=%s\n' "$event_kind" "$value"
    done
    if [[ -r "$job_cgroup/memory.pressure" ]]; then
      printf 'memory.pressure.available=true\n'
      for pressure_kind in some full; do
        value=$(awk -v key="$pressure_kind" '$1 == key {for (i=1; i<=NF; ++i) if ($i ~ /^total=/) {sub(/^total=/, "", $i); print $i}}' "$job_cgroup/memory.pressure"); [[ "$value" =~ ^[0-9]+$ ]]; printf 'memory.pressure.%s_total=%s\n' "$pressure_kind" "$value"
      done
    else
      printf 'memory.pressure.available=false\nmemory.pressure.some_total=unavailable\nmemory.pressure.full_total=unavailable\n'
    fi
    for key in cpuset.cpus.effective cpuset.mems.effective; do [[ -r "$job_cgroup/$key" ]]; value=$(< "$job_cgroup/$key"); [[ -n "$value" ]]; printf '%s=%s\n' "$key" "$value"; done
  } > "$output.tmp"
  mv -T -- "$output.tmp" "$output"
}

phase=topology-before
{ lscpu -e=CPU,CORE,SOCKET,NODE,ONLINE; numactl --hardware || true; cat /proc/self/cgroup; } > "$run_root/topology_before.log" 2>&1
phase=runtime-preflight
srun --ntasks=1 --cpus-per-task="$cores" --cpu-bind=verbose,threads --mem-bind=verbose,local \
  julia --compiled-modules=no --startup-file=no --threads=1 --project="$project" \
  -e 'using FuzzifiED; @assert VERSION==v"1.11.7"; @assert Base.pkgversion(FuzzifiED)==v"1.3.0"; println("runtime pinned")' \
  > "$run_root/runtime_preflight.log" 2>&1
task_affinity=$(srun --ntasks=1 --cpus-per-task="$cores" --cpu-bind=verbose,threads --mem-bind=verbose,local bash -c "awk '/^Cpus_allowed_list:/ {print \$2}' /proc/self/status")
[[ -n "$task_affinity" ]]
job_cgroup=$(resolve_job_cgroup)
capture_cgroup "$run_root/cgroup_before.meta"
export N67_JOB_CGROUP="$job_cgroup" N67_RESOURCE_SAMPLE_OUT="$run_root/cgroup_sample.meta"
phase="cold-00m-oversolve-s${nstates}"
srun --ntasks=1 --cpus-per-task="$cores" --cpu-bind=verbose,threads --mem-bind=verbose,local \
  python3 -B "$monitor" julia --compiled-modules=no --startup-file=no --threads=1 --project="$project" \
  "$worker" --nms="$nm" --u1=0.197 --h1=-0.0985 --nstates=48 --target-nstates=48 --anchor-nstates="$nstates" \
  --scale=current --scalar-delta-max=4.2 --eig-tol=1e-8 --ncv=0 --num-th="$cores" \
  --cache-dir="$run_root/cache" --outdir="$run_root/sector" --stage=sectors --sector-select=00m \
  > "$run_root/sector.log" 2>&1
phase=post-run-telemetry
capture_cgroup "$run_root/cgroup_after.meta" "$run_root/cgroup_sample.meta"
{ date -u +captured_utc=%Y-%m-%dT%H:%M:%SZ; sstat -j "$SLURM_JOB_ID" --allsteps --format=JobID,AveRSS,MaxRSS,MaxVMSize,AveCPU -P || true; } > "$run_root/sstat_after.log" 2>&1
phase=resource-gate
python3 -B "$resource_gate" "$run_root" 34359738368 --expected-cores "$cores" --output "$run_root/resource_gate.json" > "$run_root/resource_gate.log"
phase=oversolve-shard-gate
PYTHONPATH="$operations:$project/o5_run" python3 -B "$gate" "$run_root" "$nm" "$cores" "$nstates" "$snapshot" --output "$run_root/oversolve_gate.json" > "$run_root/oversolve_gate.log"
phase=oversolve-diagnostic-completed
