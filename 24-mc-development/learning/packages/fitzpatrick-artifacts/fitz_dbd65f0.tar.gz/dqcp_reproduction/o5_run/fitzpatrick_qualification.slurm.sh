#!/usr/bin/env bash
#SBATCH --job-name=o5_fitz_qual
#SBATCH --partition=normal
#SBATCH --constraint=amd
#SBATCH --exclude=example-node-384-4
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=256
#SBATCH --threads-per-core=1
#SBATCH --exclusive
#SBATCH --mem=180G
#SBATCH --time=08:00:00
#SBATCH --no-requeue

# Arguments: immutable snapshot root, fresh run root, comma-separated N (6..8).
# This is a qualification job only: no coupling grid and no N9/N10 submission.
set -euo pipefail
shared=/scratch/researcher/fuzzy_sphere_o5_paper_scale_20260829
snapshot=$(realpath -e -- "$1")
run_root=$2
nms=$3
[[ "$(dirname -- "$snapshot")" == "$shared/versions" && "${snapshot##*/}" =~ ^fitz_[0-9a-f]+$ && -f "$snapshot/snapshot.sha256" ]]
run_parent="$shared/results/fitzpatrick_continuation_20260904"
[[ "$(realpath -e -- "$(dirname -- "$run_root")")" == "$run_parent" ]]
[[ "${run_root##*/}" =~ ^[A-Za-z0-9._-]+$ && "${run_root##*/}" != . && "${run_root##*/}" != .. ]]
run_root="$run_parent/${run_root##*/}"
[[ ! -e "$run_root" && ! -L "$run_root" ]]
[[ "$nms" =~ ^[678](,[678])*$ ]]
IFS=, read -r -a sizes <<< "$nms"
declare -A seen_sizes=()
for nm in "${sizes[@]}"; do
  [[ -z "${seen_sizes[$nm]:-}" ]]
  seen_sizes[$nm]=1
done
mkdir -- "$run_root"
cd -- "$snapshot"
sha256sum --strict -c snapshot.sha256 > "$run_root/source_verification.log"
project="$snapshot/dqcp_reproduction"
worker="$project/o5_run/o5_fitzpatrick_generator.jl"
audit="$project/o5_run/audit_fitzpatrick_continuation.py"
julia="$shared/runtime/julia-1.10.12/bin/julia"
export JULIA_DEPOT_PATH="$shared/depot" JULIA_NUM_THREADS=1 JULIA_PKG_PRECOMPILE_AUTO=0
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export OMP_NUM_THREADS=32 OMP_DYNAMIC=FALSE OMP_PROC_BIND=spread OMP_PLACES=threads OMP_WAIT_POLICY=PASSIVE
printf 'job_id=%s\nnode=%s\nsnapshot=%s\nnms=%s\n' "$SLURM_JOB_ID" "$(hostname)" "$snapshot" "$nms" > "$run_root/launch.meta"
date -u +started_utc=%Y-%m-%dT%H:%M:%SZ >> "$run_root/launch.meta"
failures=0
finish() {
  rc=$?
  trap - EXIT
  printf 'exit_code=%s\nfailed_checks=%s\nphysical_accepted=false\n' "$rc" "$failures" > "$run_root/exit.meta.tmp"
  date -u +finished_utc=%Y-%m-%dT%H:%M:%SZ >> "$run_root/exit.meta.tmp"
  mv -T -- "$run_root/exit.meta.tmp" "$run_root/exit.meta"
  exit "$rc"
}
trap finish EXIT
srun --ntasks=1 --cpus-per-task="$SLURM_CPUS_PER_TASK" --cpu-bind=threads --mem-bind=local \
  "$julia" --compiled-modules=no --startup-file=no --threads=1 --project="$project" \
  -e 'using FuzzifiED; @assert VERSION==v"1.10.12"; @assert Base.pkgversion(FuzzifiED)==v"1.3.0"; println("runtime pinned")'
run_point() {
  local label=$1 source=$2 target=$3 anchor=$4 scale=$5 window=$6 threshold=$7
  local output="$run_root/n${nm}_${label}"
  echo "START N=$nm $label $(date -u +%FT%TZ)"
  srun --ntasks=1 --cpus-per-task="$SLURM_CPUS_PER_TASK" --cpu-bind=threads --mem-bind=local \
    /usr/bin/time -v "$julia" --compiled-modules=no --startup-file=no --threads=1 --project="$project" \
    "$worker" --nms="$nm" --nstates="$source" --target-nstates="$target" --anchor-nstates="$anchor" \
    --scale="$scale" --scalar-delta-max="$window" --k2-threshold="$threshold" --num-th=32 \
    --cache-dir="$run_root/cache" --outdir="$output" \
    > "$run_root/n${nm}_${label}.log" 2>&1
}
for nm in "${sizes[@]}"; do
  anchor=64; fine_anchor=96; baseline=n${nm}_warm
  if [[ "$nm" == 8 ]]; then anchor=96; fine_anchor=128; baseline=n8_anchor96; fi
  run_point stress 48 48 "$anchor" stress Inf 0.8
  python3 -B "$audit" --baseline "$project/o5_run/results_fitzpatrick_hotstart/$baseline" \
    --candidate "$run_root/n${nm}_stress" --output "$run_root/n${nm}_regression.json"
  run_point current_coarse 48 48 "$anchor" current 4.2 0.25
  run_point current_fine 64 64 "$fine_anchor" current 4.2 0.25
  if ! python3 -B "$audit" --coarse "$run_root/n${nm}_current_coarse" \
    --fine "$run_root/n${nm}_current_fine" --output "$run_root/n${nm}_cutoff.json"; then
    failures=$((failures+1))
  fi
  if [[ "$nm" == 8 ]]; then
    for axis in source target anchor; do
      source=48; target=48; depth="$anchor"
      case "$axis" in source) source=64;; target) target=64;; anchor) depth="$fine_anchor";; esac
      run_point "current_${axis}" "$source" "$target" "$depth" current 4.2 0.25
      if ! python3 -B "$audit" --coarse "$run_root/n${nm}_current_coarse" \
        --fine "$run_root/n${nm}_current_${axis}" --output "$run_root/n${nm}_${axis}_cutoff.json"; then
        failures=$((failures+1))
      fi
    done
  fi
  for threshold in 0.1 0.5 0.8; do
    run_point "threshold_${threshold}" 64 64 "$fine_anchor" current 4.2 "$threshold"
  done
done
# A zero exit means diagnostics completed and scalar numerical budgets passed;
# it is NOT primary identification, complete window certification or a critical point.
[[ "$failures" == 0 ]]
