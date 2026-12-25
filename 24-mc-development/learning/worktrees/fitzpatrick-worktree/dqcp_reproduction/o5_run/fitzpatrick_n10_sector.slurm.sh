#!/usr/bin/env bash
#SBATCH --job-name=o5_fitz_n10_sector
#SBATCH --partition=7day
#SBATCH --exclude=example-node-384-4
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=48
#SBATCH --threads-per-core=1
#SBATCH --exclusive
#SBATCH --mem=300G
#SBATCH --time=2-00:00:00
#SBATCH --no-requeue

# Usage: SNAPSHOT FRESH_RUN_ROOT 00m|10p|10m|20p|20m|11m
# The completed 00p48 pilot is reused and therefore deliberately refused here.
# Every invocation has one writer and a fresh isolated cache directory.
set -euo pipefail
[[ $# == 3 ]]
shared=/scratch/researcher/fuzzy_sphere_o5_paper_scale_20260829
snapshot=$(realpath -e -- "$1")
run_root=$2
sector=$3
[[ "$(dirname -- "$snapshot")" == "$shared/versions" && "${snapshot##*/}" =~ ^fitz_[0-9a-f]+$ ]]
[[ -f "$snapshot/snapshot.sha256" && -f "$snapshot/COMMIT" ]]
run_parent="$shared/results/fitzpatrick_continuation_20260904"
[[ "$(realpath -e -- "$(dirname -- "$run_root")")" == "$run_parent" ]]
[[ "${run_root##*/}" =~ ^[A-Za-z0-9._-]+$ && "${run_root##*/}" != . && "${run_root##*/}" != .. ]]
run_root="$run_parent/${run_root##*/}"
[[ ! -e "$run_root" && ! -L "$run_root" ]]
[[ "${SLURM_CPUS_PER_TASK:-0}" -ge 48 ]]
case "$sector" in
  00m)
    source=48; target=48; anchor=96
    [[ "${SLURM_MEM_PER_NODE:-0}" -ge 460800 ]]
    [[ "$(hostname -s)" == xeon8474c-512-0 ]]
    ;;
  10p|10m|20p|20m|11m)
    source=48; target=48; anchor=96
    [[ "${SLURM_MEM_PER_NODE:-0}" -ge 307200 ]]
    [[ "$(hostname -s)" =~ ^example-node-384-[0-3]$ ]]
    ;;
  *) echo 'Unsupported N10 coarse sector (00p is the verified pilot)' >&2; exit 2;;
esac
[[ "$(hostname -s)" != example-node-384-4 ]]
mkdir -- "$run_root"
cd -- "$snapshot"
phase=source-verification
finish() {
  rc=$?
  trap - EXIT
  printf 'exit_code=%s\nlast_phase=%s\nphysical_accepted=false\n' "$rc" "$phase" > "$run_root/exit.meta.tmp"
  date -u +finished_utc=%Y-%m-%dT%H:%M:%SZ >> "$run_root/exit.meta.tmp"
  mv -T -- "$run_root/exit.meta.tmp" "$run_root/exit.meta"
  exit "$rc"
}
trap finish EXIT
sha256sum --strict -c snapshot.sha256 > "$run_root/source_verification.log"
project="$snapshot/dqcp_reproduction"
worker="$project/o5_run/o5_fitzpatrick_generator.jl"
gate="$project/o5_run/check_fitzpatrick_sector_shard.py"
identity_gate="$project/o5_run/verify_fitzpatrick_cache_identity.jl"
monitor="$project/o5_run/measure_fitzpatrick_process.py"
julia="$shared/runtime/julia-1.10.12/bin/julia"
export JULIA_DEPOT_PATH="$shared/depot" JULIA_NUM_THREADS=1 JULIA_PKG_PRECOMPILE_AUTO=0
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export OMP_NUM_THREADS=48 OMP_DYNAMIC=FALSE OMP_PROC_BIND=spread OMP_PLACES=threads OMP_WAIT_POLICY=PASSIVE
printf 'job_id=%s\nnode=%s\nsnapshot=%s\nsector=%s\nnm=10\nsource_nstates=%s\ntarget_nstates=%s\nanchor_nstates=%s\nu1=0.197\nh1=-0.0985\nscale=current\nscalar_delta_max=4.2\neig_tol=1e-8\nncv=0\nnative_threads=48\nphysical_accepted=false\n' \
  "$SLURM_JOB_ID" "$(hostname)" "$snapshot" "$sector" "$source" "$target" "$anchor" > "$run_root/launch.meta"
printf 'commit=%s\n' "$(< "$snapshot/COMMIT")" >> "$run_root/launch.meta"
date -u +started_utc=%Y-%m-%dT%H:%M:%SZ >> "$run_root/launch.meta"
cat "$run_root/launch.meta"
phase=runtime-preflight
srun --ntasks=1 --cpus-per-task=48 --cpu-bind=threads --mem-bind=local \
  "$julia" --compiled-modules=no --startup-file=no --threads=1 --project="$project" \
  -e 'using FuzzifiED; @assert VERSION==v"1.10.12"; @assert Base.pkgversion(FuzzifiED)==v"1.3.0"; println("runtime pinned")'
srun --ntasks=1 --cpus-per-task=48 --cpu-bind=threads --mem-bind=local \
  python3 -B "$monitor" python3 -B -c 'import resource; print("resource monitor ready")'
phase="n10-coarse-sector-$sector"
srun --ntasks=1 --cpus-per-task=48 --cpu-bind=threads --mem-bind=local \
  python3 -B "$monitor" "$julia" --compiled-modules=no --startup-file=no --threads=1 --project="$project" \
  "$worker" --nms=10 --u1=0.197 --h1=-0.0985 \
  --nstates="$source" --target-nstates="$target" --anchor-nstates="$anchor" \
  --scale=current --scalar-delta-max=4.2 --eig-tol=1e-8 --ncv=0 --num-th=48 \
  --cache-dir="$run_root/cache" --outdir="$run_root/sector" \
  --stage=sectors --sector-select="$sector" > "$run_root/sector.log" 2>&1
phase="n10-coarse-sector-$sector-validation"
python3 -B "$gate" "$run_root" "$sector" "$snapshot" --output "$run_root/shard_gate.json" \
  > "$run_root/shard_gate.log"
phase="n10-coarse-sector-$sector-canonical-identity"
caches=("$run_root"/cache/*.fitzec)
[[ "${#caches[@]}" == 1 && -f "${caches[0]}" ]]
"$julia" --compiled-modules=no --startup-file=no --threads=1 --project="$project" \
  "$identity_gate" "${caches[0]}" > "$run_root/identity_gate.log"
phase="n10-coarse-sector-$sector-completed"
