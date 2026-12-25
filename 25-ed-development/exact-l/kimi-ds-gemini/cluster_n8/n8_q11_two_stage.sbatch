#!/bin/bash
#SBATCH --partition=long
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --hint=nomultithread
#SBATCH --threads-per-core=1
#SBATCH --mem=128G
#SBATCH --time=2-00:00:00
#SBATCH --output=n8-q11-%j.out
#SBATCH --error=n8-q11-%j.err

# Run the frozen pre-Kimi q11 exporter, then the current exact-L q11 regression.
# Pass absolute paths: DEPLOY immutable-snapshot LEGACY_ROOT OUTPUT_BASE.
set -euo pipefail

EXPECTED_LEGACY_ROOT="/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/baselines/pre_kimi_q11_snapshot_20260920"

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
    die "usage: sbatch n8_q11_two_stage.sbatch DEPLOY LEGACY_ROOT OUTPUT_BASE"
fi

[[ -n "${SLURM_JOB_ID:-}" ]] || die "must run inside a Slurm job"
[[ "$SLURM_JOB_ID" =~ ^[0-9]+$ ]] || die "unexpected SLURM_JOB_ID: $SLURM_JOB_ID"
[[ "${SLURM_CPUS_PER_TASK:-}" =~ ^[1-9][0-9]*$ ]] || die "SLURM_CPUS_PER_TASK must be a positive integer"
CORES="$SLURM_CPUS_PER_TASK"
[[ "$CORES" -eq 8 ]] || die "this resource profile is sized for exactly 8 CPUs per task"

command -v scontrol >/dev/null 2>&1 || die "scontrol is required to identify the Slurm cluster"
SLURM_CONFIG="$(scontrol show config 2>/dev/null)" || die "cannot read Slurm cluster configuration"
ACTUAL_CLUSTER="$(printf '%s\n' "$SLURM_CONFIG" | awk -F= \
    '/^[[:space:]]*ClusterName[[:space:]]*=/ { gsub(/[[:space:]]/, "", $2); print tolower($2); exit }')"
# cluster-example is the SSH/canonical alias; Slurm reports only `bootstrapcluster`.
case "$ACTUAL_CLUSTER" in
    bootstrapcluster) ;;
    *) die "this wrapper is for cluster-example; Slurm reports cluster '$ACTUAL_CLUSTER'" ;;
esac
[[ -n "${SLURM_CLUSTER_NAME:-}" ]] ||
    die "SLURM_CLUSTER_NAME is missing; refusing to infer or overwrite the Slurm runtime identity"
if [[ "${SLURM_CLUSTER_NAME,,}" != "$ACTUAL_CLUSTER" ]]; then
    die "SLURM_CLUSTER_NAME conflicts with scontrol config: $SLURM_CLUSTER_NAME vs $ACTUAL_CLUSTER"
fi
export N8_CLUSTER_NAME=cluster-example N8_SLURM_CONFIG_CLUSTER="$ACTUAL_CLUSTER"

DEPLOY="$(realpath -e -- "$1")" || die "deployment path does not exist: $1"
[[ "$2" == "$EXPECTED_LEGACY_ROOT" ]] ||
    die "LEGACY_ROOT must be the immutable q11 snapshot at $EXPECTED_LEGACY_ROOT"
[[ ! -L "$2" ]] || die "LEGACY_ROOT must not be a symlink: $2"
LEGACY_ROOT="$(realpath -e -- "$2")" || die "legacy q11 snapshot path does not exist: $2"
[[ "$LEGACY_ROOT" == "$EXPECTED_LEGACY_ROOT" ]] ||
    die "resolved LEGACY_ROOT is not the required immutable q11 snapshot: $LEGACY_ROOT"
[[ -d "$LEGACY_ROOT" && ! -L "$LEGACY_ROOT" ]] ||
    die "LEGACY_ROOT must be a real directory, not a symlink"
command -v find >/dev/null 2>&1 || die "find is required to verify the legacy snapshot is immutable"
LEGACY_MUTABLE_PATH="$(find "$LEGACY_ROOT" \( -type l -o -perm /222 -o -writable \) -print -quit)" ||
    die "cannot inspect legacy snapshot paths for write permissions or symlinks"
[[ -z "$LEGACY_MUTABLE_PATH" ]] ||
    die "legacy snapshot contains a writable path or symlink: $LEGACY_MUTABLE_PATH"
OUTPUT_BASE_CANDIDATE="$(realpath -m -- "$3")" || die "cannot resolve output path: $3"
if path_is_within "$OUTPUT_BASE_CANDIDATE" "$DEPLOY"; then
    die "OUTPUT_BASE must be outside the frozen deployment"
fi
if path_is_within "$OUTPUT_BASE_CANDIDATE" "$LEGACY_ROOT"; then
    die "OUTPUT_BASE must be outside the immutable legacy q11 snapshot"
fi
mkdir -p -- "$OUTPUT_BASE_CANDIDATE" || die "cannot create output base: $OUTPUT_BASE_CANDIDATE"
OUTPUT_BASE="$(realpath -e -- "$OUTPUT_BASE_CANDIDATE")" || die "cannot resolve created output base"
if path_is_within "$OUTPUT_BASE" "$DEPLOY"; then
    die "resolved OUTPUT_BASE is inside the frozen deployment"
fi
if path_is_within "$OUTPUT_BASE" "$LEGACY_ROOT"; then
    die "resolved OUTPUT_BASE is inside the immutable legacy q11 snapshot"
fi

JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
MEASURE="$DEPLOY/cluster/measure.py"
EXPORTER="$DEPLOY/experiments/legacy_n8_q11_export.jl"
REGRESSION="$DEPLOY/experiments/n8_q11_global_regression.jl"

[[ -x "$JULIA" ]] || die "Julia 1.11.7 executable is missing: $JULIA"
[[ -f "$DEPLOY/Project.toml" ]] || die "deployment Project.toml is missing: $DEPLOY/Project.toml"
[[ -f "$DEPLOY/Manifest.toml" ]] || die "deployment Manifest.toml is missing: $DEPLOY/Manifest.toml"
[[ -f "$MEASURE" ]] || die "resource sampler is missing: $MEASURE"
[[ -f "$EXPORTER" ]] || die "legacy q11 exporter is missing: $EXPORTER"
[[ -f "$REGRESSION" ]] || die "current q11 regression is missing: $REGRESSION"
[[ -f "$LEGACY_ROOT/Project.toml" ]] || die "legacy Project.toml is missing"
[[ -f "$LEGACY_ROOT/Manifest.toml" ]] || die "legacy Manifest.toml is missing"
[[ -f "$LEGACY_ROOT/dqcp_k_projection/dqcp_k_projection.jl" ]] ||
    die "frozen pre-Kimi q11 source is missing under LEGACY_ROOT"
[[ -f "$LEGACY_ROOT/dqcp_analysis/so5_dqcp_ope_block.jl" ]] ||
    die "frozen pre-Kimi eight-sector q11 contract is missing under LEGACY_ROOT"
[[ -f "$LEGACY_ROOT/dqcp_analysis/so5_dqcp_ope.jl" ]] ||
    die "frozen q11 sector-contract include is missing under LEGACY_ROOT"
command -v python3 >/dev/null 2>&1 || die "python3 is not available on the compute node"
command -v srun >/dev/null 2>&1 || die "srun is not available inside this allocation"

RUN_DIR="$OUTPUT_BASE/n8_q11_${SLURM_JOB_ID}"
if path_is_within "$RUN_DIR" "$DEPLOY"; then
    die "job output would be inside the frozen deployment"
fi
if path_is_within "$RUN_DIR" "$LEGACY_ROOT"; then
    die "job output would be inside LEGACY_ROOT"
fi
mkdir -- "$RUN_DIR" || die "job output already exists or cannot be created: $RUN_DIR"
mkdir -p -- "$RUN_DIR/logs" "$RUN_DIR/telemetry" "$RUN_DIR/depot"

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
        status="execution_completed"
    else
        status="failed"
    fi
    printf 'job\t%s\t%s\t%s\t%s\t%s\t%s\t%s\tq11 supplement only; this does not certify overall N=8 physics\n' \
        "$status" "$exit_code" "$JOB_START_UTC" "$finished" \
        "$N8_DEPLOYMENT_ID" "$N8_SOURCE_MANIFEST_SHA256" "$N8_BASE_COMMIT" \
        >> "$RUN_DIR/status.tsv" || true
    exit "$exit_code"
}
trap write_job_exit EXIT

export JULIA_DEPOT_PATH="$RUN_DIR/depot:$DEPLOY/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot:"
export JULIA_PKG_PRECOMPILE_AUTO=0
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 JULIA_EXCLUSIVE=0
export N8_INITIAL_NEV=42 N8_MAX_STATES=160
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

run_measured_stage() {
    local stage="$1"
    local telemetry_dir="$2"
    local log_file="$3"
    local detail="$4"
    shift 4

    local started finished rc stage_status
    mkdir -p -- "$telemetry_dir"
    started="$(date -u +%Y-%m-%dT%H:%M:%SZ)"
    printf '%s\n' "[$started] starting $stage: $detail"
    if srun --exact --nodes=1 --ntasks=1 --cpus-per-task="$CORES" --cpu-bind=cores \
        python3 "$MEASURE" --bind-physical --output "$telemetry_dir" --cpus "$CORES" -- \
        "$@" 2>&1 | tee "$log_file"; then
        rc=0
    else
        rc="$?"
    fi
    finished="$(date -u +%Y-%m-%dT%H:%M:%SZ)"
    if [[ "$rc" -eq 0 ]]; then
        stage_status="completed"
    else
        stage_status="failed"
    fi
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
        "$stage" "$stage_status" "$rc" "$started" "$finished" \
        "$N8_DEPLOYMENT_ID" "$N8_SOURCE_MANIFEST_SHA256" "$N8_BASE_COMMIT" "$detail" \
        >> "$RUN_DIR/status.tsv"
    printf '[%s] finished %s with exit code %s\n' "$finished" "$stage" "$rc"
    return "$rc"
}

if run_measured_stage \
    legacy_q11_export \
    "$RUN_DIR/telemetry/legacy_q11_export" \
    "$RUN_DIR/logs/legacy_q11_export.log" \
    "frozen pre-Kimi q11 source export" \
    "$JULIA" --startup-file=no --compiled-modules=no --threads="$CORES" --gcthreads=1 \
    --project="$LEGACY_ROOT" "$EXPORTER" \
    "--legacy-root=$LEGACY_ROOT" "--outdir=$RUN_DIR/legacy_q11_export"; then
    :
else
    stage_rc="$?"
    exit "$stage_rc"
fi

for required in q11_states.csv q11_vectors.jls manifest.tsv manifest.tsv.sha256; do
    [[ -s "$RUN_DIR/legacy_q11_export/$required" ]] || die "legacy exporter omitted $required"
done

if run_measured_stage \
    current_q11_regression \
    "$RUN_DIR/telemetry/current_q11_regression" \
    "$RUN_DIR/logs/current_q11_regression.log" \
    "current exact-L q11 regression against the frozen export" \
    "$JULIA" --startup-file=no --compiled-modules=no --threads="$CORES" --gcthreads=1 \
    --project="$DEPLOY" "$REGRESSION" \
    "$RUN_DIR/legacy_q11_export" "$RUN_DIR/current_q11_regression"; then
    :
else
    stage_rc="$?"
    exit "$stage_rc"
fi

printf 'q11 runner exited zero. Review its summary.toml and run_manifest.toml for the recorded gate statuses.\n'
printf 'Overall N=8 remains incomplete until q00 raw240, Atlas 20x72, K/OPE, and other required gates pass.\n'
printf 'job_output=%s\n' "$RUN_DIR"
