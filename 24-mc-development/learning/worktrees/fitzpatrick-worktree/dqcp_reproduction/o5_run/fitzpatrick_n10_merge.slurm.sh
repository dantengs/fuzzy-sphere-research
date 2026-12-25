#!/usr/bin/env bash
#SBATCH --job-name=o5_fitz_n10_merge
#SBATCH --partition=7day
#SBATCH --exclude=example-node-384-4
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=12:00:00
#SBATCH --no-requeue

# Usage: SNAPSHOT FRESH_MERGE_ROOT PILOT_ROOT ROOT00M ROOT10P ROOT10M ROOT20P ROOT20M ROOT11M
# Submission must add afterok on all six new shard jobs.  The merger then
# independently rehashes all seven sources and creates same-filesystem links.
set -euo pipefail
[[ $# == 9 ]]
shared=/scratch/researcher/fuzzy_sphere_o5_paper_scale_20260829
snapshot=$(realpath -e -- "$1")
merge_root=$2
shift 2
roots=("$@")
[[ "$(dirname -- "$snapshot")" == "$shared/versions" && "${snapshot##*/}" =~ ^fitz_[0-9a-f]+$ ]]
[[ -f "$snapshot/snapshot.sha256" && -f "$snapshot/COMMIT" ]]
run_parent="$shared/results/fitzpatrick_continuation_20260904"
[[ "$(realpath -e -- "$(dirname -- "$merge_root")")" == "$run_parent" ]]
[[ "${merge_root##*/}" =~ ^[A-Za-z0-9._-]+$ && "${merge_root##*/}" != . && "${merge_root##*/}" != .. ]]
merge_root="$run_parent/${merge_root##*/}"
[[ ! -e "$merge_root" && ! -L "$merge_root" ]]
for root in "${roots[@]}"; do
  [[ "$(realpath -e -- "$(dirname -- "$root")")" == "$run_parent" ]]
done
[[ "$(hostname -s)" != example-node-384-4 ]]
mkdir -- "$merge_root"
cd -- "$snapshot"
phase=source-verification
finish() {
  rc=$?
  trap - EXIT
  printf 'exit_code=%s\nlast_phase=%s\nphysical_accepted=false\n' "$rc" "$phase" > "$merge_root/exit.meta.tmp"
  date -u +finished_utc=%Y-%m-%dT%H:%M:%SZ >> "$merge_root/exit.meta.tmp"
  mv -T -- "$merge_root/exit.meta.tmp" "$merge_root/exit.meta"
  exit "$rc"
}
trap finish EXIT
sha256sum --strict -c snapshot.sha256 > "$merge_root/source_verification.log"
merger="$snapshot/dqcp_reproduction/o5_run/merge_fitzpatrick_cache_shards.py"
identity_gate="$snapshot/dqcp_reproduction/o5_run/verify_fitzpatrick_cache_identity.jl"
julia="$shared/runtime/julia-1.10.12/bin/julia"
printf 'job_id=%s\nnode=%s\nsnapshot=%s\ncommit=%s\ndependency=%s\nphysical_accepted=false\n' \
  "$SLURM_JOB_ID" "$(hostname)" "$snapshot" "$(< "$snapshot/COMMIT")" "${SLURM_JOB_DEPENDENCY:-unknown}" \
  > "$merge_root/launch.meta"
date -u +started_utc=%Y-%m-%dT%H:%M:%SZ >> "$merge_root/launch.meta"
phase=n10-coarse-cache-validation-and-hardlink-merge
python3 -B "$merger" "$merge_root/mergedcache" "$snapshot" \
  --source "00p=${roots[0]}::sector_00p_48/sector_receipts.csv::sector_00p_48.log" \
  --source "00m=${roots[1]}::sector/sector_receipts.csv::sector.log" \
  --source "10p=${roots[2]}::sector/sector_receipts.csv::sector.log" \
  --source "10m=${roots[3]}::sector/sector_receipts.csv::sector.log" \
  --source "20p=${roots[4]}::sector/sector_receipts.csv::sector.log" \
  --source "20m=${roots[5]}::sector/sector_receipts.csv::sector.log" \
  --source "11m=${roots[6]}::sector/sector_receipts.csv::sector.log" \
  > "$merge_root/merge.log"
phase=n10-coarse-cache-canonical-identity
caches=("$merge_root"/mergedcache/*.fitzec)
[[ "${#caches[@]}" == 7 ]]
"$julia" --compiled-modules=no --startup-file=no --threads=1 \
  "$identity_gate" "${caches[@]}" > "$merge_root/identity_gate.log"
phase=n10-coarse-cache-merged-expected7
