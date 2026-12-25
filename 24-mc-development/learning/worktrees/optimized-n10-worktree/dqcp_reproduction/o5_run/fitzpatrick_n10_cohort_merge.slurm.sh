#!/usr/bin/env bash
#SBATCH --job-name=o5_n10_cohort_merge
#SBATCH --partition=7day
#SBATCH --nodelist=xeon8474c-512-0
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=12:00:00
#SBATCH --no-requeue

# Usage: ... ROOT11M [REPLACEMENT_AUTHORITY_OR_DASH]
# This is metadata/hash work only: a nonexclusive two-core job on a permitted
# Intel node.  It never writes sector data and never accepts physics.
set -euo pipefail
[[ $# == 11 || $# == 12 ]]

shared=/scratch/researcher/fuzzy_sphere_o5_paper_scale_20260829
run_parent="$shared/results/fitzpatrick_continuation_20260904"
wave_tag=b5d7c7f49b076610
snapshot=$(realpath -e -- "$1")
deployment=$(realpath -e -- "$2")
merge_root=$3
cohort=$4
shift 4
roots=("$@")
replacement_authority=-
if [[ "${#roots[@]}" == 8 ]]; then replacement_authority=${roots[7]}; unset 'roots[7]'; roots=("${roots[@]}"); fi
tags=(00p 00m 10p 10m 20p 20m 11m)

[[ "$snapshot" == "$shared/versions/fitz_f7e1013" && -f "$snapshot/snapshot.sha256" && -f "$snapshot/COMMIT" ]]
[[ "$deployment" =~ ^$shared/versions/fitz_f7e1013_n10continuation_[0-9a-f]{16}$ ]]
[[ ! -L "$deployment" && -f "$deployment/operations.sha256" ]]
[[ "$cohort" == coarse || "$cohort" == fine ]]
[[ "$(realpath -e -- "$(dirname -- "$merge_root")")" == "$run_parent" ]]
content_tag=${deployment##*_}
[[ "$merge_root" == "$run_parent/n10${cohort}_f7e1013_${wave_tag}_merge_${content_tag}" ]]
[[ ! -e "$merge_root" && ! -L "$merge_root" ]]
[[ "${SLURM_JOB_PARTITION:-}" == 7day && "${SLURM_CPUS_PER_TASK:-0}" -eq 2 ]]
[[ "${SLURM_MEM_PER_NODE:-0}" -ge 8192 && "${SLURM_JOB_NUM_NODES:-0}" -eq 1 && "${SLURM_NTASKS:-0}" -eq 1 ]]
[[ -z "${SLURM_ARRAY_JOB_ID:-}" && -z "${SLURM_ARRAY_TASK_ID:-}" ]]
[[ "$(hostname -s)" == xeon8474c-512-0 ]]
! env | cut -d= -f1 | grep -q '^SBATCH_'
for index in "${!tags[@]}"; do
  if [[ "$cohort:$index" == fine:0 && "$replacement_authority" != - ]]; then [[ -f "$replacement_authority" && ! -L "$replacement_authority" ]]; else [[ "${roots[$index]}" == "$run_parent/n10${cohort}_f7e1013_${wave_tag}_${tags[$index]}" ]]; fi
  [[ ! -L "${roots[$index]}" && -d "${roots[$index]}" ]]
done

mkdir -- "$merge_root"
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

(cd "$snapshot" && sha256sum --strict -c snapshot.sha256) > "$merge_root/source_verification.log"
(cd "$deployment" && sha256sum --strict -c operations.sha256) > "$merge_root/deployment_verification.log"
source /etc/profile.d/modules.sh
module purge
module load julia/1.11.7
julia_executable=$(command -v julia)
julia_version=$(julia --version)
[[ -x "$julia_executable" && "$julia_version" == 'julia version 1.11.7' ]]
printf 'job_id=%s\nnode=%s\nsnapshot=%s\ndeployment=%s\ncohort=%s\njulia_executable=%s\njulia_version=%s\nphysical_accepted=false\n' \
  "$SLURM_JOB_ID" "$(hostname -s)" "$snapshot" "$deployment" "$cohort" "$julia_executable" "$julia_version" > "$merge_root/launch.meta"
printf 'dependency=%s\n' "${SLURM_JOB_DEPENDENCY:-unknown}" >> "$merge_root/launch.meta"

phase="n10-${cohort}-exact-seven-hardlink-merge"
merger="$deployment/merge_fitzpatrick_n10_cohort_cache.py"
receipt_tool="$deployment/verify_fitzpatrick_n10_cohort_receipt.py"
authority_options=(); [[ "$replacement_authority" == - ]] || authority_options=(--replacement-authority "$replacement_authority")
python3 -B "$merger" "$merge_root/mergedcache" "$snapshot" "$cohort" \
  --source "00p=${roots[0]}" --source "00m=${roots[1]}" --source "10p=${roots[2]}" \
  --source "10m=${roots[3]}" --source "20p=${roots[4]}" --source "20m=${roots[5]}" \
  --source "11m=${roots[6]}" "${authority_options[@]}" > "$merge_root/merge.log"

phase="n10-${cohort}-julia-identity-gate"
caches=("$merge_root"/mergedcache/*.fitzec)
[[ "${#caches[@]}" == 7 ]]
julia --compiled-modules=no --startup-file=no --threads=1 --project="$snapshot/dqcp_reproduction" \
  "$snapshot/dqcp_reproduction/o5_run/verify_fitzpatrick_cache_identity.jl" "${caches[@]}" \
  > "$merge_root/identity_gate.log"
phase="n10-${cohort}-full-data-receipt"
python3 -B "$receipt_tool" "$merge_root/mergedcache" "$snapshot" "$cohort" --verify-data \
  --output "$merge_root/cohort_merged_cache_receipt.json" > "$merge_root/cohort_merged_cache_receipt.log"
phase="n10-${cohort}-merge-completed"
