#!/usr/bin/env bash
#SBATCH --job-name=o5_fitz_scale
#SBATCH --partition=normal
#SBATCH --exclude=example-node-384-4
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=48
#SBATCH --threads-per-core=1
#SBATCH --exclusive
#SBATCH --mem=260G
#SBATCH --time=24:00:00
#SBATCH --no-requeue

# Usage: SNAPSHOT FRESH_RUN_ROOT n9-validation|n10-pilot
# N10 is deliberately ONLY a 48-state 00p sector/resource pilot. It does not
# start a full N10 point, enlarge a coupling grid, or claim physical acceptance.
# Each sector runs in a separate Julia process. A single sequential writer
# owns this run's cache (the existing cache lock covers the whole directory).
set -euo pipefail
[[ $# == 3 ]]
shared=/scratch/researcher/fuzzy_sphere_o5_paper_scale_20260829
snapshot=$(realpath -e -- "$1")
run_root=$2
mode=$3
[[ "$(dirname -- "$snapshot")" == "$shared/versions" && "${snapshot##*/}" =~ ^fitz_[0-9a-f]+$ ]]
[[ -f "$snapshot/snapshot.sha256" && -f "$snapshot/COMMIT" ]]
run_parent="$shared/results/fitzpatrick_continuation_20260904"
[[ "$(realpath -e -- "$(dirname -- "$run_root")")" == "$run_parent" ]]
[[ "${run_root##*/}" =~ ^[A-Za-z0-9._-]+$ && "${run_root##*/}" != . && "${run_root##*/}" != .. ]]
run_root="$run_parent/${run_root##*/}"
[[ ! -e "$run_root" && ! -L "$run_root" ]]
[[ "${SLURM_CPUS_PER_TASK:-0}" -ge 48 ]]
case "$mode" in
  n9-validation) nm=9; [[ "${SLURM_MEM_PER_NODE:-0}" -ge 266240 ]];;
  n10-pilot) nm=10; [[ "${SLURM_MEM_PER_NODE:-0}" -ge 460800 ]];;
  *) echo 'Unsupported mode' >&2; exit 2;;
esac
[[ "$(hostname -s)" != example-node-384-4 ]]
mkdir -- "$run_root"
cd -- "$snapshot"
phase=source-verification
failures=0
finish() {
  rc=$?
  trap - EXIT
  printf 'exit_code=%s\nfailed_checks=%s\nlast_phase=%s\nphysical_accepted=false\n' "$rc" "$failures" "$phase" > "$run_root/exit.meta.tmp"
  date -u +finished_utc=%Y-%m-%dT%H:%M:%SZ >> "$run_root/exit.meta.tmp"
  mv -T -- "$run_root/exit.meta.tmp" "$run_root/exit.meta"
  exit "$rc"
}
trap finish EXIT
sha256sum --strict -c snapshot.sha256 > "$run_root/source_verification.log"
project="$snapshot/dqcp_reproduction"
worker="$project/o5_run/o5_fitzpatrick_generator.jl"
audit="$project/o5_run/audit_fitzpatrick_continuation.py"
gate="$project/o5_run/check_fitzpatrick_scale_point.py"
monitor="$project/o5_run/measure_fitzpatrick_process.py"
julia="$shared/runtime/julia-1.10.12/bin/julia"
export JULIA_DEPOT_PATH="$shared/depot" JULIA_NUM_THREADS=1 JULIA_PKG_PRECOMPILE_AUTO=0
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export OMP_NUM_THREADS=48 OMP_DYNAMIC=FALSE OMP_PROC_BIND=spread OMP_PLACES=threads OMP_WAIT_POLICY=PASSIVE
printf 'job_id=%s\nnode=%s\nsnapshot=%s\nmode=%s\nnm=%s\nu1=0.197\nh1=-0.0985\nscale=current\nscalar_delta_max=4.2\neig_tol=1e-8\nncv=0\nnative_threads=48\n' "$SLURM_JOB_ID" "$(hostname)" "$snapshot" "$mode" "$nm" > "$run_root/launch.meta"
printf 'commit=%s\n' "$(< "$snapshot/COMMIT")" >> "$run_root/launch.meta"
date -u +started_utc=%Y-%m-%dT%H:%M:%SZ >> "$run_root/launch.meta"
cat "$run_root/launch.meta"
phase=runtime-preflight
srun --ntasks=1 --cpus-per-task=48 --cpu-bind=threads --mem-bind=local \
  "$julia" --compiled-modules=no --startup-file=no --threads=1 --project="$project" \
  -e 'using FuzzifiED; @assert VERSION==v"1.10.12"; @assert Base.pkgversion(FuzzifiED)==v"1.3.0"; println("runtime pinned")'
srun --ntasks=1 --cpus-per-task=48 --cpu-bind=threads --mem-bind=local \
  python3 -B "$monitor" python3 -B -c 'import resource; print("resource monitor ready")'

run_worker() {
  local label=$1 source=$2 target=$3 anchor=$4
  shift 4
  phase="$label"
  echo "START N=$nm $label $(date -u +%FT%TZ)"
  srun --ntasks=1 --cpus-per-task=48 --cpu-bind=threads --mem-bind=local \
    python3 -B "$monitor" "$julia" --compiled-modules=no --startup-file=no --threads=1 --project="$project" \
    "$worker" --nms="$nm" --u1=0.197 --h1=-0.0985 \
    --nstates="$source" --target-nstates="$target" --anchor-nstates="$anchor" \
    --scale=current --scalar-delta-max=4.2 --eig-tol=1e-8 --ncv=0 --num-th=48 \
    --cache-dir="$run_root/cache" --outdir="$run_root/$label" "$@" \
    > "$run_root/$label.log" 2>&1
  echo "END N=$nm $label $(date -u +%FT%TZ)"
}

if [[ "$mode" == n10-pilot ]]; then
  run_worker sector_00p_48 48 48 96 --stage=sectors --sector-select=00p
  run_worker sector_00p_48_replay 48 48 96 --stage=sectors --sector-select=00p --cache-only=true
  phase=n10-sector-pilot-completed
  # Sector publication validates all states and writes a hash/identity marker;
  # this receipt has its own small-artifact completion marker. Other sectors,
  # N10 closure, the 96-state anchor, and cross-sector memory remain untested.
  echo 'N10 00p 48-state pilot done; inspect cache receipt, RSS and wall time before further N10 work.'
  exit 0
fi

for sector in 00p 00m 10p 10m 20p 20m 11m; do
  run_worker "coarse_sector_$sector" 48 48 96 --stage=sectors --sector-select="$sector"
done
run_worker current_coarse 48 48 96 --stage=point --cache-only=true --k2-threshold=0.25
# A failed local flag is recorded, not confused with successful program exit.
# Still compute the independently deeper window to diagnose insufficient depth.
if ! python3 -B "$gate" "$run_root/current_coarse" "$nm" "$snapshot" > "$run_root/current_coarse_gate.json"; then
  failures=$((failures+1))
fi
for sector in 00p 00m 10p 10m 20p 20m 11m; do
  run_worker "fine_sector_$sector" 64 64 128 --stage=sectors --sector-select="$sector"
done
run_worker current_fine 64 64 128 --stage=point --cache-only=true --k2-threshold=0.25
python3 -B "$gate" "$run_root/current_fine" "$nm" "$snapshot" > "$run_root/current_fine_gate.json"
if ! python3 -B "$audit" --coarse "$run_root/current_coarse" --fine "$run_root/current_fine" \
  --output "$run_root/cutoff.json" > "$run_root/cutoff_audit.log"; then
  failures=$((failures+1))
fi
for axis in source target anchor; do
  source=48; target=48; anchor=96
  case "$axis" in source) source=64;; target) target=64;; anchor) anchor=128;; esac
  run_worker "current_$axis" "$source" "$target" "$anchor" --stage=point --cache-only=true --k2-threshold=0.25
  if ! python3 -B "$gate" "$run_root/current_$axis" "$nm" "$snapshot" > "$run_root/current_${axis}_gate.json"; then
    failures=$((failures+1))
  fi
  if ! python3 -B "$audit" --coarse "$run_root/current_coarse" --fine "$run_root/current_$axis" \
    --output "$run_root/${axis}_cutoff.json" > "$run_root/${axis}_cutoff_audit.log"; then
    failures=$((failures+1))
  fi
done
for threshold in 0.1 0.5 0.8; do
  run_worker "threshold_$threshold" 64 64 128 --stage=point --cache-only=true --k2-threshold="$threshold"
  if ! python3 -B "$gate" "$run_root/threshold_$threshold" "$nm" "$snapshot" > "$run_root/threshold_${threshold}_gate.json"; then
    failures=$((failures+1))
  fi
done
phase=n9-numerical-diagnostics-completed
# Threshold-to-threshold observable/identity stability is a subsequent review,
# not established by each threshold's local validation. No automatic N10 chain.
[[ "$failures" == 0 ]]
