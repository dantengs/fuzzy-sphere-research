#!/usr/bin/env bash

# One cold sector or one cache-only point for the bounded N=6,7 benchmark wave.
# All scheduler resources are supplied by the reviewed submission wrapper.
set -euo pipefail

# SNAPSHOT OPERATIONS FRESH_RUN_ROOT NM sector:TAG|point-cache-only CORES CACHE_OR_DASH [REPEAT]
[[ $# == 7 || $# == 8 ]]
snapshot=$(realpath -e -- "$1")
operations=$(realpath -e -- "$2")
run_root=$3
nm=$4
mode=$5
cores=$6
cache_arg=$7
repeat=${8:-1}

shared=/scratch/researcher/fuzzy_sphere_o5_paper_scale_20260829
run_parent="$shared/results/fitzpatrick_continuation_20260904"
[[ "$snapshot" == "$shared/versions/fitz_f7e1013" ]]
[[ "$(dirname -- "$operations")" == "$shared/versions" ]]
[[ "${operations##*/}" =~ ^fitz_f7e1013_n67opt_[0-9a-f]{16}$ ]]
[[ -f "$operations/operations.sha256" ]]
[[ "$nm" == 6 || "$nm" == 7 ]]
[[ "$cores" == 24 || "$cores" == 48 || "$cores" == 96 ]]
[[ "$repeat" =~ ^[1-9][0-9]*$ ]]
[[ "${SLURM_CPUS_PER_TASK:-0}" -eq "$cores" ]]
[[ "${SLURM_MEM_PER_NODE:-0}" -eq 32768 ]]
[[ "${SLURM_JOB_NUM_NODES:-0}" -eq 1 && "${SLURM_NTASKS:-0}" -eq 1 ]]
[[ -z "${SLURM_ARRAY_JOB_ID:-}" && -z "${SLURM_ARRAY_TASK_ID:-}" ]]
[[ -z "${SLURM_THREADS_PER_CORE:-}" || "${SLURM_THREADS_PER_CORE}" -eq 1 ]]
[[ "$(hostname -s)" != example-node-384-4 ]]
[[ "$(realpath -e -- "$(dirname -- "$run_root")")" == "$run_parent" ]]
[[ "${run_root##*/}" =~ ^n67opt_[A-Za-z0-9._-]+$ ]]
[[ ! -e "$run_root" && ! -L "$run_root" ]]

case "$mode" in
  sector:00p|sector:00m|sector:10p|sector:10m|sector:20p|sector:20m|sector:11m)
    [[ "$cache_arg" == - ]]
    case_kind=sector
    sector=${mode#sector:}
    ;;
  point-cache-only)
    case_kind=point
    source_cache=$(realpath -e -- "$cache_arg")
    [[ -d "$source_cache" && ! -L "$source_cache" ]]
    [[ $(find "$source_cache" -maxdepth 1 -type f -name '*.fitzec' -printf . | wc -c) -eq 7 ]]
    [[ $(find "$source_cache" -maxdepth 1 -type f -name '*.fitzec.complete.sha256' -printf . | wc -c) -eq 7 ]]
    ;;
  *) echo "unsupported benchmark mode" >&2; exit 2;;
esac

mkdir -- "$run_root"
cd -- "$snapshot"
phase=source-verification
finish() {
  local rc=$? gate_name
  trap - EXIT
  {
    printf 'exit_code=%s\nlast_phase=%s\nphysical_accepted=false\n' "$rc" "$phase"
    date -u +finished_utc=%Y-%m-%dT%H:%M:%SZ
  } > "$run_root/exit.meta.tmp"
  mv -T -- "$run_root/exit.meta.tmp" "$run_root/exit.meta"
  if [[ "$rc" -eq 0 && "$phase" == benchmark-case-completed ]]; then
    gate_name=sector_gate.json
    [[ "$case_kind" == point ]] && gate_name=point_gate.json
    if ! (
      cd "$run_root"
      evidence=(exit.meta exit.meta.complete.sha256
        resource_gate.json resource_gate.json.complete.sha256
        "$gate_name" "$gate_name.complete.sha256"
        launch.meta effective_job.scontrol topology_before.log
        cgroup_before.meta cgroup_after.meta cgroup_sample.meta sstat_after.log
        source_verification.log operations_verification.log
        protected_sources_before.log protected_sources_after.log)
      if [[ "$case_kind" == point ]]; then
        evidence+=(point.log point_gate.log source_cache_before.sha256 source_cache_after.sha256)
      else
        evidence+=(sector.log sector_gate.log sector/sector_receipts.csv
          sector/sector_receipts.csv.complete.sha256)
      fi
      sha256sum -- exit.meta | awk '{print $1}' > exit.meta.complete.sha256.tmp
      mv -T -- exit.meta.complete.sha256.tmp exit.meta.complete.sha256
      sha256sum -- "${evidence[@]}" > completion.sha256.tmp
      mv -T -- completion.sha256.tmp completion.sha256
    ); then
      rc=1
      phase=completion-publication
      {
        printf 'exit_code=%s\nlast_phase=%s\nphysical_accepted=false\n' "$rc" "$phase"
        date -u +finished_utc=%Y-%m-%dT%H:%M:%SZ
      } > "$run_root/exit.meta.tmp"
      mv -T -- "$run_root/exit.meta.tmp" "$run_root/exit.meta"
    fi
  fi
  exit "$rc"
}
trap finish EXIT

sha256sum --strict -c snapshot.sha256 > "$run_root/source_verification.log"
(cd "$operations" && sha256sum --strict -c operations.sha256) > "$run_root/operations_verification.log"

project="$snapshot/dqcp_reproduction"
worker="$project/o5_run/o5_fitzpatrick_generator.jl"
monitor="$operations/measure_n67_process.py"
point_gate="$project/o5_run/check_fitzpatrick_scale_point.py"
sector_gate="$operations/check_fitzpatrick_n67_sector_shard.py"
resource_gate="$operations/check_fitzpatrick_n67_resources.py"
julia="$shared/runtime/julia-1.10.12/bin/julia"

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

job_cgroup=$(resolve_job_cgroup)
capture_cgroup() {
  local output=$1 sample=${2:--} key value event_kind pressure_kind allowed
  allowed=${task_affinity:-}
  if [[ "$sample" != - && -f "$sample" ]]; then
    allowed=$(awk -F= '$1 == "task.cpus_allowed_list" {print $2}' "$sample")
  fi
  [[ -n "$allowed" ]]
  {
    printf 'captured_utc=%s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
    printf 'cgroup_path=%s\n' "$job_cgroup"
    printf 'task.cpus_allowed_list=%s\n' "$allowed"
    for key in memory.current memory.peak memory.max memory.swap.current memory.swap.peak; do
      [[ -r "$job_cgroup/$key" ]]
      value=$(< "$job_cgroup/$key")
      [[ "$value" =~ ^[0-9]+$ || "$value" == max ]]
      printf '%s=%s\n' "$key" "$value"
    done
    for event_kind in low high max oom oom_kill oom_group_kill; do
      value=$(awk -v key="$event_kind" '$1 == key {print $2}' "$job_cgroup/memory.events")
      [[ "$value" =~ ^[0-9]+$ ]]
      printf 'memory.events.%s=%s\n' "$event_kind" "$value"
    done
    if [[ -r "$job_cgroup/memory.pressure" ]]; then
      printf 'memory.pressure.available=true\n'
      for pressure_kind in some full; do
        value=$(awk -v key="$pressure_kind" '$1 == key {for (i=1; i<=NF; ++i) if ($i ~ /^total=/) {sub(/^total=/, "", $i); print $i}}' "$job_cgroup/memory.pressure")
        [[ "$value" =~ ^[0-9]+$ ]]
        printf 'memory.pressure.%s_total=%s\n' "$pressure_kind" "$value"
      done
    else
      printf 'memory.pressure.available=false\n'
      printf 'memory.pressure.some_total=unavailable\n'
      printf 'memory.pressure.full_total=unavailable\n'
    fi
    for key in cpuset.cpus.effective cpuset.mems.effective; do
      [[ -r "$job_cgroup/$key" ]]
      value=$(< "$job_cgroup/$key")
      [[ -n "$value" ]]
      printf '%s=%s\n' "$key" "$value"
    done
  } > "$output.tmp"
  mv -T -- "$output.tmp" "$output"
}

check_protected_sources() {
  (
    cd "$project/o5_run"
    printf '%s  %s\n' \
      4b3f820cd43b9799673319a6808b5512008d206a3b031a65dd06410c0e9039af o5_fitzpatrick_generator.jl \
      f092fa3d0a21dcb1cde38c17d7920f947dfb689d6e1248550730d21a3316f79b o5_fitzpatrick_eigencache.jl \
      04848d3dba01dd0f2d9a57fc15ef168333b2e98c0b9b6c500a0a52a9161c559e o5_fitzpatrick_hotstart.jl \
      5ef3ce0b24071fea2e83d72dd85a85b128e3e5f83b347b02b877ab89b71248b6 o5_vector_scan.jl \
      | sha256sum --strict -c -
  )
}
check_protected_sources > "$run_root/protected_sources_before.log"

export JULIA_DEPOT_PATH="$shared/depot" JULIA_NUM_THREADS=1 JULIA_PKG_PRECOMPILE_AUTO=0
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export OMP_NUM_THREADS="$cores" OMP_DYNAMIC=FALSE OMP_PROC_BIND=spread OMP_PLACES=threads OMP_WAIT_POLICY=PASSIVE

nfs_device=$(stat -c %d "$run_parent")
nfs_mount_identity=$(findmnt -rn -o FSTYPE,SOURCE,TARGET \
  | awk '$1 ~ /^nfs/ && $3 == "/nfs/work" {print; found=1} END {if (!found) exit 1}')
[[ -n "$nfs_mount_identity" && "$(stat -c %d "$run_root")" == "$nfs_device" ]]
if [[ "$case_kind" == point ]]; then
  [[ "$(stat -c %d "$source_cache")" == "$nfs_device" ]]
fi

{
  printf 'job_id=%s\nnode=%s\nsnapshot=%s\noperations=%s\nrun_root=%s\n' \
    "$SLURM_JOB_ID" "$(hostname -s)" "$snapshot" "$operations" "$run_root"
  printf 'nm=%s\nmode=%s\ncores=%s\nrepeat=%s\nu1=0.197\nh1=-0.0985\n' \
    "$nm" "$mode" "$cores" "$repeat"
  printf 'source_nstates=48\ntarget_nstates=48\nanchor_nstates=96\n'
  printf 'scale=current\nscalar_delta_max=4.2\nk2_threshold=0.25\neig_tol=1e-8\nncv=0\n'
  printf 'julia_threads=1\nblas_threads=1\nnative_threads=%s\nphysical_accepted=false\n' "$cores"
  printf 'allocated_memory_bytes=34359738368\nslurm_mem_per_node_mib=%s\n' "$SLURM_MEM_PER_NODE"
  printf 'omp_num_threads=%s\nomp_dynamic=%s\nomp_proc_bind=%s\nomp_places=%s\n' \
    "$OMP_NUM_THREADS" "$OMP_DYNAMIC" "$OMP_PROC_BIND" "$OMP_PLACES"
  printf 'cpu_model=%s\n' "$(lscpu | awk -F: '$1 ~ /^Model name/ && !found {sub(/^[[:space:]]+/, "", $2); print $2; found=1}')"
  printf 'nfs_mount_identity=%s\n' "$nfs_mount_identity"
  printf 'batch_affinity=%s\n' "$(taskset -pc $$ 2>&1 | tr '\n' ' ')"
  printf 'commit=%s\n' "$(< "$snapshot/COMMIT")"
  date -u +started_utc=%Y-%m-%dT%H:%M:%SZ
} > "$run_root/launch.meta"
scontrol show job -o "$SLURM_JOB_ID" > "$run_root/effective_job.scontrol"
{
  lscpu -e=CPU,CORE,SOCKET,NODE,ONLINE
  printf '\nnumactl_hardware\n'
  numactl --hardware || true
  printf '\ncgroup\n'
  cat /proc/self/cgroup
} > "$run_root/topology_before.log" 2>&1

phase=runtime-preflight
srun --ntasks=1 --cpus-per-task="$cores" --cpu-bind=verbose,threads --mem-bind=verbose,local \
  "$julia" --compiled-modules=no --startup-file=no --threads=1 --project="$project" \
  -e 'using FuzzifiED; @assert VERSION==v"1.10.12"; @assert Base.pkgversion(FuzzifiED)==v"1.3.0"; println("runtime pinned")' \
  > "$run_root/runtime_preflight.log" 2>&1
task_affinity=$(srun --ntasks=1 --cpus-per-task="$cores" --cpu-bind=threads --mem-bind=local \
  bash -c "awk '/^Cpus_allowed_list:/ {print \$2}' /proc/self/status")
[[ -n "$task_affinity" ]]
capture_cgroup "$run_root/cgroup_before.meta"
export N67_JOB_CGROUP="$job_cgroup"
export N67_RESOURCE_SAMPLE_OUT="$run_root/cgroup_sample.meta"

if [[ "$case_kind" == sector ]]; then
  phase="cold-sector-$sector"
  srun --ntasks=1 --cpus-per-task="$cores" --cpu-bind=verbose,threads --mem-bind=verbose,local \
    python3 -B "$monitor" "$julia" --compiled-modules=no --startup-file=no \
    --threads=1 --project="$project" "$worker" \
    --nms="$nm" --u1=0.197 --h1=-0.0985 \
    --nstates=48 --target-nstates=48 --anchor-nstates=96 \
    --scale=current --scalar-delta-max=4.2 --eig-tol=1e-8 --ncv=0 --num-th="$cores" \
    --cache-dir="$run_root/cache" --outdir="$run_root/sector" \
    --stage=sectors --sector-select="$sector" \
    > "$run_root/sector.log" 2>&1
  phase="cold-sector-$sector-gate"
  PYTHONPATH="$operations:$project/o5_run" python3 -B "$sector_gate" \
    "$run_root" "$nm" "$sector" "$snapshot" --output "$run_root/sector_gate.json" \
    > "$run_root/sector_gate.log"
else
  phase=merged-cache-before
  (
    cd "$source_cache"
    sha256sum -- *.fitzec.complete.sha256 merge_manifest.json \
      merge_manifest.json.complete.sha256
  ) > "$run_root/source_cache_before.sha256"
  phase=cache-only-point
  srun --ntasks=1 --cpus-per-task="$cores" --cpu-bind=verbose,threads --mem-bind=verbose,local \
    python3 -B "$monitor" "$julia" --compiled-modules=no --startup-file=no \
    --threads=1 --project="$project" "$worker" \
    --nms="$nm" --u1=0.197 --h1=-0.0985 \
    --nstates=48 --target-nstates=48 --anchor-nstates=96 \
    --scale=current --scalar-delta-max=4.2 --eig-tol=1e-8 --ncv=0 --num-th="$cores" \
    --cache-dir="$source_cache" --outdir="$run_root/point" \
    --stage=point --cache-only=true --k2-threshold=0.25 \
    > "$run_root/point.log" 2>&1
  phase=merged-cache-after
  (
    cd "$source_cache"
    sha256sum -- *.fitzec.complete.sha256 merge_manifest.json \
      merge_manifest.json.complete.sha256
  ) > "$run_root/source_cache_after.sha256"
  cmp --silent "$run_root/source_cache_before.sha256" "$run_root/source_cache_after.sha256"
  phase=cache-only-point-gate
  PYTHONPATH="$operations:$project/o5_run" python3 -B "$operations/check_fitzpatrick_n67_point.py" \
    single "$run_root/point" "$nm" "$snapshot" "$run_root/point_gate.json" \
    > "$run_root/point_gate.log"
fi

phase=post-run-telemetry
capture_cgroup "$run_root/cgroup_after.meta" "$run_root/cgroup_sample.meta"
{
  date -u +captured_utc=%Y-%m-%dT%H:%M:%SZ
  sstat -j "$SLURM_JOB_ID" --allsteps --format=JobID,AveCPU,AveRSS,MaxRSS,MaxVMSize,MaxDiskRead,MaxDiskWrite -P || true
} > "$run_root/sstat_after.log" 2>&1
phase=resource-gate
python3 -B "$resource_gate" "$run_root" 34359738368 --expected-cores "$cores" \
  --output "$run_root/resource_gate.json" > "$run_root/resource_gate.log"
check_protected_sources > "$run_root/protected_sources_after.log"
cmp --silent "$run_root/protected_sources_before.log" "$run_root/protected_sources_after.log"
phase=benchmark-case-completed
