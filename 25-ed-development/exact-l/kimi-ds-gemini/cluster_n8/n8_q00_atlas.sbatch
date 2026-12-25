#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --hint=nomultithread
#SBATCH --threads-per-core=1
#SBATCH --mem=128G
#SBATCH --time=1-00:00:00
#SBATCH --output=n8-q00-atlas-%j.out
#SBATCH --error=n8-q00-atlas-%j.err

# Run the independent q00 Atlas 20-tuple x 72-state regression on cluster-example.
# Pass absolute paths: DEPLOY ATLAS_DIR OUTPUT_BASE.
set -euo pipefail

die() {
    printf 'ERROR: %s\n' "$*" >&2
    exit 2
}

path_is_within() {
    local candidate="${1%/}"
    local root="${2%/}"
    [[ -z "$candidate" ]] && candidate="/"
    [[ -z "$root" ]] && root="/"
    if [[ "$root" == "/" ]]; then
        [[ "$candidate" == "/" || "$candidate" == /* ]]
    else
        [[ "$candidate" == "$root" || "$candidate" == "$root/"* ]]
    fi
}

if [[ "$#" -ne 3 ]]; then
    die "usage: sbatch n8_q00_atlas.sbatch DEPLOY ATLAS_DIR OUTPUT_BASE"
fi
[[ -n "${SLURM_JOB_ID:-}" && "$SLURM_JOB_ID" =~ ^[0-9]+$ ]] ||
    die "must run inside a Slurm job with a numeric SLURM_JOB_ID"
[[ "${SLURM_CPUS_PER_TASK:-}" =~ ^[1-9][0-9]*$ ]] ||
    die "SLURM_CPUS_PER_TASK must be a positive integer"
CORES="$SLURM_CPUS_PER_TASK"
[[ "$CORES" -eq 8 ]] || die "this resource profile is sized for exactly 8 CPUs per task"

command -v scontrol >/dev/null 2>&1 || die "scontrol is required to identify the Slurm cluster"
SLURM_CONFIG="$(scontrol show config 2>/dev/null)" || die "cannot read Slurm cluster configuration"
ACTUAL_CLUSTER="$(printf '%s\n' "$SLURM_CONFIG" | awk -F= \
    '/^[[:space:]]*ClusterName[[:space:]]*=/ { gsub(/[[:space:]]/, "", $2); print tolower($2); exit }')"
# cluster-example is the SSH/canonical alias; Slurm reports only `bootstrapcluster`.
case "$ACTUAL_CLUSTER" in
    bootstrapcluster) ;;
    *) die "this wrapper is for cluster-example; Slurm config reports cluster '$ACTUAL_CLUSTER'" ;;
esac
[[ -n "${SLURM_CLUSTER_NAME:-}" ]] ||
    die "SLURM_CLUSTER_NAME is missing; refusing to infer or overwrite the Slurm runtime identity"
if [[ "${SLURM_CLUSTER_NAME,,}" != "$ACTUAL_CLUSTER" ]]; then
    die "SLURM_CLUSTER_NAME conflicts with Slurm config: $SLURM_CLUSTER_NAME vs $ACTUAL_CLUSTER"
fi
export N8_CLUSTER_NAME=cluster-example N8_SLURM_CONFIG_CLUSTER="$ACTUAL_CLUSTER"

DEPLOY="$(realpath -e -- "$1")" || die "deployment path does not exist: $1"
ATLAS_DIR="$(realpath -e -- "$2")" || die "Atlas directory does not exist: $2"
[[ -d "$ATLAS_DIR" && -r "$ATLAS_DIR" ]] || die "ATLAS_DIR must be a readable directory"
for required in physical_multiplet_membership.csv spectrum_sector_states.csv spectrum_normalized.csv; do
    [[ -s "$ATLAS_DIR/$required" && -r "$ATLAS_DIR/$required" ]] ||
        die "Atlas input is missing or unreadable: $ATLAS_DIR/$required"
done
OUTPUT_BASE_CANDIDATE="$(realpath -m -- "$3")" || die "cannot resolve output path: $3"
if path_is_within "$OUTPUT_BASE_CANDIDATE" "$DEPLOY"; then
    die "OUTPUT_BASE must be outside the frozen deployment"
fi
if path_is_within "$OUTPUT_BASE_CANDIDATE" "$ATLAS_DIR"; then
    die "OUTPUT_BASE must be outside the read-only ATLAS_DIR"
fi

JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
MEASURE="$DEPLOY/cluster/measure.py"
REGRESSION="$DEPLOY/experiments/n8_atlas_regression.jl"
[[ -x "$JULIA" ]] || die "Julia 1.11.7 executable is missing: $JULIA"
[[ -f "$DEPLOY/Project.toml" && -f "$DEPLOY/Manifest.toml" ]] ||
    die "deployment Project.toml or Manifest.toml is missing"
[[ -f "$MEASURE" ]] || die "resource sampler is missing: $MEASURE"
[[ -f "$REGRESSION" ]] || die "Atlas regression is missing: $REGRESSION"
command -v python3 >/dev/null 2>&1 || die "python3 is not available on the compute node"
command -v sha256sum >/dev/null 2>&1 || die "sha256sum is not available on the compute node"
command -v srun >/dev/null 2>&1 || die "srun is not available inside this allocation"

mkdir -p -- "$OUTPUT_BASE_CANDIDATE" || die "cannot create output base: $OUTPUT_BASE_CANDIDATE"
OUTPUT_BASE="$(realpath -e -- "$OUTPUT_BASE_CANDIDATE")" || die "cannot resolve created output base"
if path_is_within "$OUTPUT_BASE" "$DEPLOY"; then
    die "resolved OUTPUT_BASE is inside the frozen deployment"
fi
if path_is_within "$OUTPUT_BASE" "$ATLAS_DIR"; then
    die "resolved OUTPUT_BASE is inside the read-only ATLAS_DIR"
fi
RUN_DIR="$OUTPUT_BASE/n8_q00_atlas_${SLURM_JOB_ID}"
if path_is_within "$RUN_DIR" "$DEPLOY"; then
    die "job output would be inside the frozen deployment"
fi
if path_is_within "$RUN_DIR" "$ATLAS_DIR"; then
    die "job output would be inside ATLAS_DIR"
fi
mkdir -- "$RUN_DIR" || die "job output already exists or cannot be created: $RUN_DIR"
mkdir -p -- "$RUN_DIR/logs" "$RUN_DIR/telemetry" "$RUN_DIR/results" "$RUN_DIR/depot"

exec > >(tee -a "$RUN_DIR/job.log") 2>&1
[[ -r "$DEPLOY/cluster_n8/deployment_identity.sh" ]] ||
    die "deployment identity verifier is missing: $DEPLOY/cluster_n8/deployment_identity.sh"
source "$DEPLOY/cluster_n8/deployment_identity.sh"
n8_verify_deployment_identity "$DEPLOY" "$RUN_DIR"
JOB_START_UTC="$(date -u +%Y-%m-%dT%H:%M:%SZ)"
printf 'record\tstatus\texit_code\tstarted_utc\tfinished_utc\tdeployment_id\tsource_manifest_sha256\tbase_commit\tdetail\n' \
    > "$RUN_DIR/status.tsv"

write_job_exit() {
    local exit_code="$?"
    local status finished
    trap - EXIT
    finished="$(date -u +%Y-%m-%dT%H:%M:%SZ)"
    if [[ "$exit_code" -eq 0 ]]; then
        status="exit_zero"
    else
        status="nonzero_exit"
    fi
    printf 'job\t%s\t%s\t%s\t%s\t%s\t%s\t%s\tprocess status only; read atlas_gate_status in summary.toml\n' \
        "$status" "$exit_code" "$JOB_START_UTC" "$finished" \
        "$N8_DEPLOYMENT_ID" "$N8_SOURCE_MANIFEST_SHA256" "$N8_BASE_COMMIT" \
        >> "$RUN_DIR/status.tsv" || true
    exit "$exit_code"
}
trap write_job_exit EXIT

export JULIA_DEPOT_PATH="$RUN_DIR/depot:$DEPLOY/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot:"
export JULIA_PKG_PRECOMPILE_AUTO=0
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 JULIA_EXCLUSIVE=0
export N8_INITIAL_NEV=80 N8_MAX_STATES=160
export N8_SOLVER_TOL=1e-8 N8_SOLVER_ATOL=1e-7 N8_SOLVER_MAXITER=1200

{
    printf 'cluster_name=cluster-example\nslurm_cluster_name=%s\nslurm_config_cluster_name=%s\n' \
        "$ACTUAL_CLUSTER" "$ACTUAL_CLUSTER"
    printf 'job_id=%s\ncpus_per_task=%s\ndeployment_id=%s\nsource_manifest_sha256=%s\nbase_commit=%s\n' \
        "$SLURM_JOB_ID" "$CORES" "$N8_DEPLOYMENT_ID" \
        "$N8_SOURCE_MANIFEST_SHA256" "$N8_BASE_COMMIT"
    date -u +%Y-%m-%dT%H:%M:%SZ
    hostname
    scontrol show job "$SLURM_JOB_ID" || printf 'WARNING: scontrol show job failed\n'
} > "$RUN_DIR/node.txt" 2>&1
(
    cd "$ATLAS_DIR"
    sha256sum -- physical_multiplet_membership.csv spectrum_sector_states.csv spectrum_normalized.csv
) > "$RUN_DIR/atlas_inputs.sha256"

STAGE_START_UTC="$(date -u +%Y-%m-%dT%H:%M:%SZ)"
printf '[%s] starting Atlas q00 regression; input=%s\n' "$STAGE_START_UTC" "$ATLAS_DIR"
if srun --exact --nodes=1 --ntasks=1 --cpus-per-task="$CORES" --cpu-bind=cores \
    python3 "$MEASURE" --bind-physical --output "$RUN_DIR/telemetry/regression" --cpus "$CORES" -- \
    "$JULIA" --startup-file=no --compiled-modules=no --threads="$CORES" --gcthreads=1 \
    --project="$DEPLOY" "$REGRESSION" "$ATLAS_DIR" "$RUN_DIR/results" \
    2>&1 | tee "$RUN_DIR/logs/regression.log"; then
    STAGE_RC=0
else
    STAGE_RC="$?"
fi
STAGE_END_UTC="$(date -u +%Y-%m-%dT%H:%M:%SZ)"
if [[ "$STAGE_RC" -eq 0 ]]; then
    STAGE_STATUS="exit_zero"
else
    STAGE_STATUS="nonzero_exit"
fi
printf 'atlas_regression\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t20 tuples x 72 states; Atlas gate only\n' \
    "$STAGE_STATUS" "$STAGE_RC" "$STAGE_START_UTC" "$STAGE_END_UTC" \
    "$N8_DEPLOYMENT_ID" "$N8_SOURCE_MANIFEST_SHA256" "$N8_BASE_COMMIT" >> "$RUN_DIR/status.tsv"
printf '[%s] Atlas runner exit code=%s\noutput_root=%s\n' \
    "$STAGE_END_UTC" "$STAGE_RC" "$RUN_DIR/results"
exit "$STAGE_RC"
