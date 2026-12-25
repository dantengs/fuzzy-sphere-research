#!/usr/bin/env bash
#SBATCH --job-name=o5_fitz_n10_point
#SBATCH --partition=7day
#SBATCH --nodelist=xeon8488c-1536-0
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=48
#SBATCH --threads-per-core=1
#SBATCH --exclusive
#SBATCH --mem=1200G
#SBATCH --time=36:00:00
#SBATCH --no-requeue

# Usage: NUMERICAL_SNAPSHOT DEPLOYMENT_ROOT FRESH_OUTPUT_ROOT CONTROL_ROOT
# This is intentionally a single, cache-only N10 coarse point.  It never
# generates sectors, writes to the merged cache, or releases a fine point.
set -euo pipefail
[[ $# == 4 ]]

# The operational contract is the globally managed Julia module, rather than
# a mutable shared runtime path.  Load it before recording any runtime facts.
source /etc/profile.d/modules.sh
module purge
module load julia/1.11.7
julia_executable=$(command -v julia)
[[ -x "$julia_executable" ]]
julia_version=$(julia --version)
[[ "$julia_version" == 'julia version 1.11.7' ]]

shared=/scratch/researcher/fuzzy_sphere_o5_paper_scale_20260829
numerical_snapshot=$(realpath -e -- "$1")
deployment=$(realpath -e -- "$2")
run_root=$3
control=$(realpath -e -- "$4")
source_cache="$shared/results/fitzpatrick_continuation_20260904/n10scale_f7e1013_merge/mergedcache"
run_parent="$shared/results/fitzpatrick_continuation_20260904"
minimum_free_bytes=1319413953331  # 1.2 TiB

[[ "$numerical_snapshot" == "$shared/versions/fitz_f7e1013" ]]
[[ -f "$numerical_snapshot/snapshot.sha256" && -f "$numerical_snapshot/COMMIT" ]]
[[ "$(dirname -- "$deployment")" == "$shared/versions" && "${deployment##*/}" =~ ^fitz_f7e1013_n10point_[0-9a-f]{16}$ ]]
[[ -f "$deployment/operations.sha256" ]]
[[ "$(dirname -- "$control")" == "$run_parent" && "${control##*/}" =~ ^n10point_f7e1013_[0-9a-f]{16}_control$ ]]
[[ "$(realpath -e -- "$(dirname -- "$run_root")")" == "$run_parent" ]]
[[ "${run_root##*/}" =~ ^n10point_f7e1013_[0-9a-f]{16}_output$ ]]
[[ ! -e "$run_root" && ! -L "$run_root" ]]
[[ -d "$source_cache" && ! -L "$source_cache" ]]
! env | cut -d= -f1 | grep -q '^SBATCH_'
[[ "${SLURM_JOB_PARTITION:-}" == 7day ]]
[[ "${SLURM_CPUS_PER_TASK:-0}" -eq 48 ]]
[[ "${SLURM_MEM_PER_NODE:-0}" -ge 1228800 ]]
[[ "${SLURM_JOB_NUM_NODES:-0}" -eq 1 && "${SLURM_NTASKS:-0}" -eq 1 ]]
[[ -z "${SLURM_ARRAY_JOB_ID:-}" && -z "${SLURM_ARRAY_TASK_ID:-}" && -z "${SLURM_JOB_DEPENDENCY:-}" ]]
[[ -z "${SLURM_THREADS_PER_CORE:-}" || "${SLURM_THREADS_PER_CORE}" -eq 1 ]]
[[ "$(hostname -s)" == xeon8488c-1536-0 ]]

available_bytes=$(df -B1 --output=avail "$run_parent" | tail -n 1 | tr -cd '0-9')
[[ "$available_bytes" =~ ^[0-9]+$ && "$available_bytes" -ge "$minimum_free_bytes" ]]
[[ $(find "$source_cache" -maxdepth 1 -type f -name '*.fitzec' -printf . | wc -c) -eq 7 ]]

mkdir -- "$run_root"
cd -- "$numerical_snapshot"
phase=source-verification
finish() {
  rc=$?
  trap - EXIT
  printf 'exit_code=%s\nlast_phase=%s\nphysical_accepted=false\nfine_released=false\n' "$rc" "$phase" \
    > "$run_root/exit.meta.tmp"
  date -u +finished_utc=%Y-%m-%dT%H:%M:%SZ >> "$run_root/exit.meta.tmp"
  mv -T -- "$run_root/exit.meta.tmp" "$run_root/exit.meta"
  exit "$rc"
}
trap finish EXIT

sha256sum --strict -c snapshot.sha256 > "$run_root/source_verification.log"
(cd "$deployment" && sha256sum --strict -c operations.sha256) > "$run_root/deployment_verification.log"

project="$numerical_snapshot/dqcp_reproduction"
worker="$project/o5_run/o5_fitzpatrick_generator.jl"
gate="$project/o5_run/check_fitzpatrick_scale_point.py"
identity_gate="$project/o5_run/verify_fitzpatrick_cache_identity.jl"
monitor="$project/o5_run/measure_fitzpatrick_process.py"
receipt_tool="$deployment/verify_fitzpatrick_n10_merged_cache_receipt.py"
source_receipt="$deployment/source_cache_receipt.json"
python3 -c 'import json,sys; r=json.load(open(sys.argv[1])); assert all(x["identity"].get("julia_version")=="1.11.7" for x in r["files"])' "$source_receipt"
export JULIA_DEPOT_PATH="$shared/depot" JULIA_NUM_THREADS=1 JULIA_PKG_PRECOMPILE_AUTO=0
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export OMP_NUM_THREADS=48 OMP_DYNAMIC=FALSE OMP_PROC_BIND=spread OMP_PLACES=threads OMP_WAIT_POLICY=PASSIVE

printf 'job_id=%s\nnode=%s\nsnapshot=%s\ndeployment=%s\nsource_cache=%s\njulia_executable=%s\njulia_version=%s\nnm=10\nsource_nstates=48\ntarget_nstates=48\nanchor_nstates=96\nu1=0.197\nh1=-0.0985\nscale=current\nscalar_delta_max=4.2\nk2_threshold=0.25\neig_tol=1e-8\nncv=0\nnative_threads=48\nphysical_accepted=false\nfine_released=false\n' \
  "$SLURM_JOB_ID" "$(hostname)" "$numerical_snapshot" "$deployment" "$source_cache" "$julia_executable" "$julia_version" > "$run_root/launch.meta"
printf 'commit=%s\n' "$(< "$numerical_snapshot/COMMIT")" >> "$run_root/launch.meta"
date -u +started_utc=%Y-%m-%dT%H:%M:%SZ >> "$run_root/launch.meta"
scontrol show job -o "$SLURM_JOB_ID" > "$run_root/effective_job.scontrol"
{ date -u +captured_utc=%Y-%m-%dT%H:%M:%SZ; cat /proc/self/cgroup; } > "$run_root/cgroup_before.log" || true

phase=runtime-preflight
printf 'julia_executable=%s\njulia_version=%s\n' "$julia_executable" "$julia_version" \
  > "$run_root/julia_runtime_preflight.log"
srun --ntasks=1 --cpus-per-task=48 --cpu-bind=threads --mem-bind=local \
  julia --version >> "$run_root/julia_runtime_preflight.log"
srun --ntasks=1 --cpus-per-task=48 --cpu-bind=threads --mem-bind=local \
  julia --compiled-modules=no --startup-file=no --threads=1 --project="$project" \
  -e 'using FuzzifiED; @assert VERSION==v"1.11.7"; @assert Base.pkgversion(FuzzifiED)==v"1.3.0"; println("runtime pinned")' \
  >> "$run_root/julia_runtime_preflight.log"
srun --ntasks=1 --cpus-per-task=48 --cpu-bind=threads --mem-bind=local \
  python3 -B "$monitor" python3 -B -c 'import resource; print("resource monitor ready")'

phase=merged-cache-canonical-identity
caches=("$source_cache"/*.fitzec)
[[ "${#caches[@]}" == 7 ]]
phase=merged-cache-reviewed-receipt-before
python3 -B "$receipt_tool" "$source_cache" "$numerical_snapshot" --expected "$source_receipt" --verify-data \
  --output "$run_root/source_cache_receipt_before.json" > "$run_root/source_cache_receipt_before.log"
julia --compiled-modules=no --startup-file=no --threads=1 --project="$project" \
  "$identity_gate" "${caches[@]}" > "$run_root/source_cache_identity.log"

phase=n10-coarse-cache-only-point
srun --ntasks=1 --cpus-per-task=48 --cpu-bind=threads --mem-bind=local \
  python3 -B "$monitor" julia --compiled-modules=no --startup-file=no --threads=1 --project="$project" \
  "$worker" --nms=10 --u1=0.197 --h1=-0.0985 \
  --nstates=48 --target-nstates=48 --anchor-nstates=96 \
  --scale=current --scalar-delta-max=4.2 --eig-tol=1e-8 --ncv=0 --num-th=48 \
  --cache-dir="$source_cache" --outdir="$run_root/point" \
  --stage=point --cache-only=true --k2-threshold=0.25 > "$run_root/point.log" 2>&1

phase=merged-cache-reviewed-receipt-after
python3 -B "$receipt_tool" "$source_cache" "$numerical_snapshot" --expected "$source_receipt" --verify-data \
  --output "$run_root/source_cache_receipt_after.json" > "$run_root/source_cache_receipt_after.log"
{ date -u +captured_utc=%Y-%m-%dT%H:%M:%SZ; cat /proc/self/cgroup; sstat -j "${SLURM_JOB_ID}.batch" --format=JobID,AveRSS,MaxRSS,MaxVMSize -P; } \
  > "$run_root/cgroup_after.log" 2>&1 || printf 'cgroup_or_sstat_unavailable=true\n' >> "$run_root/cgroup_after.log"
phase=n10-coarse-cache-only-point-gate
python3 -B "$gate" "$run_root/point" 10 "$numerical_snapshot" > "$run_root/point_gate.json"
phase=n10-coarse-cache-only-point-completed
