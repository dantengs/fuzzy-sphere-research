#!/usr/bin/env bash
#SBATCH --job-name=o5_fitz_n10_resolution_sector
#SBATCH --partition=7day
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=48
#SBATCH --threads-per-core=1
#SBATCH --exclusive
#SBATCH --time=7-00:00:00
#SBATCH --no-requeue

# Usage: SNAPSHOT FRESH_RUN_ROOT coarse|fine SECTOR NODE_SPEC MEMORY DEPLOYMENT CONTROL
# Each invocation owns exactly one direct-NFS cache/output root. All fourteen
# jobs wait at a read-only authorization barrier until the complete held wave
# has passed its effective-Slurm audit and release verification.
set -euo pipefail
[[ $# == 8 ]]

shared=/scratch/researcher/fuzzy_sphere_o5_paper_scale_20260829
snapshot=$(realpath -e -- "$1")
run_root=$2
cohort=$3
sector=$4
node_spec=$5
expected_mem=$6
deployment=$(realpath -e -- "$7")
control=$(realpath -e -- "$8")
run_parent="$shared/results/fitzpatrick_continuation_20260904"
minimum_free_bytes=1319413953331
flex_nodes='example-node-384-[1-2],xeon8474c-512-[0-1]'

[[ "$snapshot" == "$shared/versions/fitz_f7e1013" ]]
[[ -f "$snapshot/snapshot.sha256" && -f "$snapshot/COMMIT" ]]
[[ "$cohort" =~ ^(coarse|fine)$ ]]
[[ "$sector" =~ ^(00p|00m|10p|10m|20p|20m|11m)$ ]]
[[ "$deployment" =~ ^$shared/versions/fitz_f7e1013_n10resolution_[0-9a-f]{16}$ ]]
[[ ! -L "$deployment" && -f "$deployment/operations.sha256" ]]
[[ "$control" =~ ^$run_parent/n10resolution_f7e1013_[0-9a-f]{16}_control$ ]]
[[ ! -L "$control" ]]
content_tag=${deployment##*_}
[[ "$control" == "$run_parent/n10resolution_f7e1013_${content_tag}_control" ]]
[[ "$(realpath -e -- "$(dirname -- "$run_root")")" == "$run_parent" ]]
[[ "$run_root" == "$run_parent/n10${cohort}_f7e1013_${content_tag}_${sector}" ]]
[[ ! -e "$run_root" && ! -L "$run_root" ]]

! env | cut -d= -f1 | grep -q '^SBATCH_'
[[ "${SLURM_JOB_PARTITION:-}" == 7day ]]
[[ "${SLURM_CPUS_PER_TASK:-0}" -eq 48 ]]
[[ "${SLURM_JOB_NUM_NODES:-0}" -eq 1 && "${SLURM_NTASKS:-0}" -eq 1 ]]
[[ -z "${SLURM_ARRAY_JOB_ID:-}" && -z "${SLURM_JOB_DEPENDENCY:-}" ]]
[[ -z "${SLURM_THREADS_PER_CORE:-}" || "${SLURM_THREADS_PER_CORE}" -eq 1 ]]

case "$cohort:$sector:$node_spec:$expected_mem" in
  coarse:00m:xeon8474c-512-0:420G) ;;
  coarse:00p:xeon8474c-512-1:330G) ;;
  fine:00m:xeon8488c-1536-0:1200G) ;;
  fine:00p:example-node-384-\[1-2\],xeon8474c-512-\[0-1\]:330G) ;;
  *:10p:example-node-384-\[1-2\],xeon8474c-512-\[0-1\]:300G) ;;
  *:10m:example-node-384-\[1-2\],xeon8474c-512-\[0-1\]:300G) ;;
  *:20p:example-node-384-\[1-2\],xeon8474c-512-\[0-1\]:300G) ;;
  *:20m:example-node-384-\[1-2\],xeon8474c-512-\[0-1\]:300G) ;;
  *:11m:example-node-384-\[1-2\],xeon8474c-512-\[0-1\]:300G) ;;
  *) echo 'unapproved N10 resolution resource mapping' >&2; exit 2 ;;
esac
if [[ "$node_spec" == "$flex_nodes" ]]; then
  [[ "$(hostname -s)" =~ ^(example-node-384-[1-2]|xeon8474c-512-[0-1])$ ]]
else
  [[ "$(hostname -s)" == "$node_spec" ]]
fi
case "$expected_mem" in
  1200G) required_mem=1228800 ;;
  420G) required_mem=430080 ;;
  330G) required_mem=337920 ;;
  300G) required_mem=307200 ;;
esac
[[ "${SLURM_MEM_PER_NODE:-0}" -ge "$required_mem" ]]
available_bytes=$(df -B1 --output=avail "$run_parent" | tail -n 1 | tr -cd '0-9')
[[ "$available_bytes" =~ ^[0-9]+$ && "$available_bytes" -ge "$minimum_free_bytes" ]]

# No output root may be created until all fourteen jobs have been released and
# re-audited. A partial release leaves only waiting jobs which the submitter
# can cancel without numerical or cache side effects.
authorization="$control/start_authorized.tsv"
authorization_marker="$authorization.complete.sha256"
for _ in $(seq 1 600); do
  [[ -f "$authorization_marker" && ! -L "$authorization_marker" ]] && break
  sleep 1
done
[[ -f "$authorization" && ! -L "$authorization" ]]
[[ -f "$authorization_marker" && ! -L "$authorization_marker" ]]
[[ "$(< "$authorization_marker")" == "$(sha256sum "$authorization" | awk '{print $1}')" ]]
[[ "$(wc -l < "$authorization")" -eq 15 ]]
pre_release_digest=$(sha256sum "$control/pre_release.sha256" | awk '{print $1}')
grep -Fqx $'pre_release_sha256\t'"$pre_release_digest" "$authorization"
grep -Fqx "$cohort"$'\t'"$sector"$'\t'"$SLURM_JOB_ID" "$authorization"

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
(cd "$deployment" && sha256sum --strict -c operations.sha256) > "$run_root/deployment_verification.log"
source /etc/profile.d/modules.sh
module purge
module load julia/1.11.7
julia_executable=$(command -v julia)
julia_version=$(julia --version)
[[ -x "$julia_executable" && "$julia_version" == 'julia version 1.11.7' ]]

project="$snapshot/dqcp_reproduction"
worker="$project/o5_run/o5_fitzpatrick_generator.jl"
gate="$deployment/check_fitzpatrick_n10_fine_sector.py"
identity_gate="$project/o5_run/verify_fitzpatrick_cache_identity.jl"
monitor="$project/o5_run/measure_fitzpatrick_process.py"
export JULIA_DEPOT_PATH="$shared/depot" JULIA_NUM_THREADS=1 JULIA_PKG_PRECOMPILE_AUTO=0
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export OMP_NUM_THREADS=48 OMP_DYNAMIC=FALSE OMP_PROC_BIND=spread OMP_PLACES=threads OMP_WAIT_POLICY=PASSIVE
if [[ "$cohort" == coarse ]]; then
  source_states=48; target_states=48; anchor_states=96
else
  source_states=64; target_states=64; anchor_states=128
fi
sector_states=$source_states
[[ "$sector" != 00m ]] || sector_states=$anchor_states
[[ "$sector" != 11m ]] || sector_states=24

printf 'job_id=%s\nnode=%s\ncohort=%s\nsector=%s\nsnapshot=%s\njulia_executable=%s\njulia_version=%s\nsource_nstates=%s\ntarget_nstates=%s\nanchor_nstates=%s\nsector_nstates=%s\nphysical_accepted=false\n' \
  "$SLURM_JOB_ID" "$(hostname)" "$cohort" "$sector" "$snapshot" "$julia_executable" "$julia_version" \
  "$source_states" "$target_states" "$anchor_states" "$sector_states" > "$run_root/launch.meta"

phase=runtime-preflight
printf 'julia_executable=%s\njulia_version=%s\n' "$julia_executable" "$julia_version" > "$run_root/julia_runtime_preflight.log"
srun --ntasks=1 --cpus-per-task=48 --cpu-bind=threads --mem-bind=local \
  julia --compiled-modules=no --startup-file=no --threads=1 --project="$project" \
  -e 'using FuzzifiED; @assert VERSION==v"1.11.7"; @assert Base.pkgversion(FuzzifiED)==v"1.3.0"; println("runtime pinned")' \
  >> "$run_root/julia_runtime_preflight.log"

phase="n10-${cohort}-sector-$sector"
srun --ntasks=1 --cpus-per-task=48 --cpu-bind=threads --mem-bind=local \
  python3 -B "$monitor" julia --compiled-modules=no --startup-file=no --threads=1 --project="$project" \
  "$worker" --nms=10 --u1=0.197 --h1=-0.0985 \
  --nstates="$source_states" --target-nstates="$target_states" --anchor-nstates="$anchor_states" \
  --scale=current --scalar-delta-max=4.2 --eig-tol=1e-8 --ncv=0 --num-th=48 \
  --cache-dir="$run_root/cache" --outdir="$run_root/sector" \
  --stage=sectors --sector-select="$sector" > "$run_root/sector.log" 2>&1

phase="n10-${cohort}-sector-$sector-validation"
python3 -B "$gate" "$run_root" "$cohort" "$sector" "$snapshot" \
  --output "$run_root/${cohort}_sector_gate.json" > "$run_root/${cohort}_sector_gate.log"
phase="n10-${cohort}-sector-$sector-canonical-identity"
caches=("$run_root"/cache/*.fitzec)
[[ "${#caches[@]}" == 1 && -f "${caches[0]}" ]]
julia --compiled-modules=no --startup-file=no --threads=1 --project="$project" \
  "$identity_gate" "${caches[0]}" > "$run_root/identity_gate.log"
phase="n10-${cohort}-sector-$sector-completed"
