#!/bin/bash
#SBATCH --job-name=fs-code-regression
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --hint=nomultithread
#SBATCH --threads-per-core=1
#SBATCH --mem=16G
# The repository's robust suite is run separately from the main suite. This
# leaves room for compilation and concurrent contract tests without claiming a
# runtime estimate from historical measurements.
#SBATCH --time=04:00:00
#SBATCH --output=fs-code-regression-%j.out
#SBATCH --error=fs-code-regression-%j.err

# Run only the repository's main code regression suite on cluster-example.
# Usage: sbatch code_regression.sbatch DEPLOY OUTPUT_BASE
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

[[ "$#" -eq 2 ]] || die "usage: sbatch code_regression.sbatch DEPLOY OUTPUT_BASE"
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
[[ -d "$DEPLOY" ]] || die "DEPLOY must be a directory"
for required in Project.toml Manifest.toml cluster/measure.py test/runtests.jl test/runtests_robust.jl test/test_submit_raw.py test/test_measure_rss_contract.py cluster_n8/n8_q00_raw240.sbatch cluster_n8/n8_q00_atlas.sbatch cluster_n8/n8_q11_two_stage.sbatch cluster_n8/deployment_identity.sh docs/n8-q00-cluster-example-submit.md docs/n8-q11-cluster-example-submit.md docs/cluster-code-regression-submit.md; do
    [[ -f "$DEPLOY/$required" && -r "$DEPLOY/$required" ]] ||
        die "deployment file is missing or unreadable: $DEPLOY/$required"
done
for required in test models packages experiments scripts cluster cluster_n8; do
    [[ -d "$DEPLOY/$required" && -r "$DEPLOY/$required" ]] ||
        die "deployment source directory is missing or unreadable: $DEPLOY/$required"
done

OUTPUT_BASE_CANDIDATE="$(realpath -m -- "$2")" || die "cannot resolve output path: $2"
if path_is_within "$OUTPUT_BASE_CANDIDATE" "$DEPLOY"; then
    die "OUTPUT_BASE must be outside the read-only deployment"
fi
mkdir -p -- "$OUTPUT_BASE_CANDIDATE" || die "cannot create output base: $OUTPUT_BASE_CANDIDATE"
OUTPUT_BASE="$(realpath -e -- "$OUTPUT_BASE_CANDIDATE")" || die "cannot resolve created output base"
if path_is_within "$OUTPUT_BASE" "$DEPLOY"; then
    die "resolved OUTPUT_BASE is inside the deployment"
fi

RUN_DIR="$OUTPUT_BASE/code_regression_${SLURM_JOB_ID}_$(date -u +%Y%m%dT%H%M%SZ)"
mkdir -- "$RUN_DIR" || die "run directory already exists or cannot be created: $RUN_DIR"
STAGE_ROOT="$RUN_DIR/source"
mkdir -p -- "$RUN_DIR/logs" "$RUN_DIR/telemetry" "$RUN_DIR/depot" "$STAGE_ROOT/results"

exec > >(tee -a "$RUN_DIR/job.log") 2>&1
source "$DEPLOY/cluster_n8/deployment_identity.sh"
n8_verify_deployment_identity "$DEPLOY" "$RUN_DIR"
JOB_START_UTC="$(date -u +%Y-%m-%dT%H:%M:%SZ)"
printf 'record\tstatus\texit_code\tstarted_utc\tfinished_utc\tdeployment_id\tsource_manifest_sha256\tbase_commit\tdetail\n' > "$RUN_DIR/status.tsv"

write_job_exit() {
    local exit_code="$?"
    local finished status
    trap - EXIT
    finished="$(date -u +%Y-%m-%dT%H:%M:%SZ)"
    if [[ "$exit_code" -eq 0 ]]; then
        status="exit_zero"
    else
        status="nonzero_exit"
    fi
    printf 'job\t%s\t%s\t%s\t%s\t%s\t%s\t%s\tcode regression job process status only\n' \
        "$status" "$exit_code" "$JOB_START_UTC" "$finished" \
        "$N8_DEPLOYMENT_ID" "$N8_SOURCE_MANIFEST_SHA256" "$N8_BASE_COMMIT" >> "$RUN_DIR/status.tsv" || true
    exit "$exit_code"
}
trap write_job_exit EXIT

JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
MEASURE="$STAGE_ROOT/cluster/measure.py"
TEST_ENTRYPOINT="$STAGE_ROOT/test/runtests.jl"
ROBUST_TEST_ENTRYPOINT="$STAGE_ROOT/test/runtests_robust.jl"
PYTHON_TEST_DIR="$STAGE_ROOT/test"
[[ -x "$JULIA" ]] || die "Julia 1.11.7 executable is missing: $JULIA"
JULIA_VERSION="$("$JULIA" --startup-file=no --version 2>&1)" || die "cannot execute Julia"
[[ "$JULIA_VERSION" == "julia version 1.11.7" ]] ||
    die "expected Julia 1.11.7, found '$JULIA_VERSION'"
command -v python3 >/dev/null 2>&1 || die "python3 is not available on the compute node"
command -v srun >/dev/null 2>&1 || die "srun is not available inside this allocation"
command -v sha256sum >/dev/null 2>&1 || die "sha256sum is not available on the compute node"
command -v find >/dev/null 2>&1 || die "find is not available on the compute node"
command -v sort >/dev/null 2>&1 || die "sort is not available on the compute node"
command -v xargs >/dev/null 2>&1 || die "xargs is not available on the compute node"
command -v cmp >/dev/null 2>&1 || die "cmp is not available on the compute node"
[[ -f "$DEPLOY/cluster/measure.py" ]] || die "resource sampler is missing: $DEPLOY/cluster/measure.py"

# Stage the complete source-relative tree used by the test harness. This keeps
# generated results (including o5_conformal.toml) out of the read-only deploy.
cp -a -- "$DEPLOY/Project.toml" "$DEPLOY/Manifest.toml" "$STAGE_ROOT/"
for tree in test models packages experiments scripts cluster; do
cp -a -- "$DEPLOY/$tree" "$STAGE_ROOT/"
done
mkdir -p -- "$STAGE_ROOT/cluster_n8" "$STAGE_ROOT/docs"
cp -- "$DEPLOY/cluster_n8/n8_q00_raw240.sbatch" "$STAGE_ROOT/cluster_n8/"
cp -- "$DEPLOY/cluster_n8/n8_q00_atlas.sbatch" "$STAGE_ROOT/cluster_n8/"
cp -- "$DEPLOY/cluster_n8/n8_q11_two_stage.sbatch" "$STAGE_ROOT/cluster_n8/"
cp -- "$DEPLOY/docs/n8-q00-cluster-example-submit.md" "$STAGE_ROOT/docs/"
cp -- "$DEPLOY/docs/n8-q11-cluster-example-submit.md" "$STAGE_ROOT/docs/"
cp -- "$DEPLOY/docs/cluster-code-regression-submit.md" "$STAGE_ROOT/docs/"

(
    cd "$DEPLOY"
    find Project.toml Manifest.toml test models packages experiments scripts cluster \
        cluster_n8/n8_q00_raw240.sbatch cluster_n8/n8_q00_atlas.sbatch \
        cluster_n8/n8_q11_two_stage.sbatch docs/n8-q00-cluster-example-submit.md \
        docs/n8-q11-cluster-example-submit.md docs/cluster-code-regression-submit.md -type f -print0 |
        LC_ALL=C sort -z | xargs -0 -r sha256sum --
) > "$RUN_DIR/source_deploy.sha256"
(
    cd "$STAGE_ROOT"
    find Project.toml Manifest.toml test models packages experiments scripts cluster \
        cluster_n8/n8_q00_raw240.sbatch cluster_n8/n8_q00_atlas.sbatch \
        cluster_n8/n8_q11_two_stage.sbatch docs/n8-q00-cluster-example-submit.md \
        docs/n8-q11-cluster-example-submit.md docs/cluster-code-regression-submit.md -type f -print0 |
        LC_ALL=C sort -z | xargs -0 -r sha256sum --
) > "$RUN_DIR/source_stage.sha256"
cmp -s -- "$RUN_DIR/source_deploy.sha256" "$RUN_DIR/source_stage.sha256" ||
    die "staged code/configuration hashes do not match the deployment"

export JULIA_DEPOT_PATH="$RUN_DIR/depot:$DEPLOY/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot:"
export JULIA_PKG_PRECOMPILE_AUTO=0
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1

{
printf 'job_id=%s\ncluster_name=cluster-example\nslurm_cluster_name=%s\nslurm_config_cluster_name=%s\npartition=%s\ncpus_per_task=%s\ndeployment_id=%s\nsource_manifest_sha256=%s\nbase_commit=%s\n' \
        "$SLURM_JOB_ID" "$ACTUAL_CLUSTER" "$ACTUAL_CLUSTER" "${SLURM_JOB_PARTITION:-unknown}" "$CORES" \
        "$N8_DEPLOYMENT_ID" "$N8_SOURCE_MANIFEST_SHA256" "$N8_BASE_COMMIT"
printf 'julia=%s\njulia_version=%s\ntest_entrypoint=%s\nrobust_test_entrypoint=%s\npython_test_dir=%s\nstaged_project=%s\n' \
	"$JULIA" "$JULIA_VERSION" "$TEST_ENTRYPOINT" "$ROBUST_TEST_ENTRYPOINT" "$PYTHON_TEST_DIR" "$STAGE_ROOT"
    date -u +%Y-%m-%dT%H:%M:%SZ
    hostname
    scontrol show job "$SLURM_JOB_ID" || printf 'WARNING: scontrol show job failed\n'
} > "$RUN_DIR/node.txt" 2>&1

STAGE_START_UTC="$(date -u +%Y-%m-%dT%H:%M:%SZ)"
printf '[%s] starting test/runtests.jl from isolated stage %s\n' "$STAGE_START_UTC" "$STAGE_ROOT"
if (
    cd "$STAGE_ROOT"
    srun --exact --nodes=1 --ntasks=1 --cpus-per-task="$CORES" --cpu-bind=cores \
        python3 "$MEASURE" --bind-physical --output "$RUN_DIR/telemetry/runtests" --cpus "$CORES" -- \
        "$JULIA" --startup-file=no --compiled-modules=no --threads="$CORES" --gcthreads=1 \
        --project="$STAGE_ROOT" "$TEST_ENTRYPOINT"
) 2>&1 | tee "$RUN_DIR/logs/runtests.log"; then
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
printf 'main_code_regression\t%s\t%s\t%s\t%s\t%s\t%s\t%s\ttest/runtests.jl; no physical N8 runner\n' \
	"$STAGE_STATUS" "$STAGE_RC" "$STAGE_START_UTC" "$STAGE_END_UTC" \
	"$N8_DEPLOYMENT_ID" "$N8_SOURCE_MANIFEST_SHA256" "$N8_BASE_COMMIT" >> "$RUN_DIR/status.tsv"

ROBUST_START_UTC="$(date -u +%Y-%m-%dT%H:%M:%SZ)"
printf '[%s] starting test/runtests_robust.jl from isolated stage %s\n' "$ROBUST_START_UTC" "$STAGE_ROOT"
if (
	cd "$STAGE_ROOT"
	srun --exact --nodes=1 --ntasks=1 --cpus-per-task="$CORES" --cpu-bind=cores \
		python3 "$MEASURE" --bind-physical --output "$RUN_DIR/telemetry/runtests_robust" --cpus "$CORES" -- \
		"$JULIA" --startup-file=no --compiled-modules=no --threads="$CORES" --gcthreads=1 \
		--project="$STAGE_ROOT" "$ROBUST_TEST_ENTRYPOINT"
) 2>&1 | tee "$RUN_DIR/logs/runtests_robust.log"; then
	ROBUST_RC=0
else
	ROBUST_RC="$?"
fi
ROBUST_END_UTC="$(date -u +%Y-%m-%dT%H:%M:%SZ)"
if [[ "$ROBUST_RC" -eq 0 ]]; then
	ROBUST_STATUS="exit_zero"
else
	ROBUST_STATUS="nonzero_exit"
fi
printf 'robust_code_regression\t%s\t%s\t%s\t%s\t%s\t%s\t%s\ttest/runtests_robust.jl; no physical N8 runner\n' \
	"$ROBUST_STATUS" "$ROBUST_RC" "$ROBUST_START_UTC" "$ROBUST_END_UTC" \
	"$N8_DEPLOYMENT_ID" "$N8_SOURCE_MANIFEST_SHA256" "$N8_BASE_COMMIT" >> "$RUN_DIR/status.tsv"

PYTHON_START_UTC="$(date -u +%Y-%m-%dT%H:%M:%SZ)"
printf '[%s] starting Python contract suite (FakeSlurm and fake RSS telemetry; no scheduler calls)\n' "$PYTHON_START_UTC"
if (
    cd "$STAGE_ROOT"
    srun --exact --nodes=1 --ntasks=1 --cpus-per-task="$CORES" --cpu-bind=cores \
        python3 "$MEASURE" --bind-physical --output "$RUN_DIR/telemetry/python_contracts" --cpus "$CORES" -- \
        python3 -m unittest discover -s "$PYTHON_TEST_DIR" -p 'test_*.py'
) 2>&1 | tee "$RUN_DIR/logs/python_contracts.log"; then
    PYTHON_RC=0
else
    PYTHON_RC="$?"
fi
PYTHON_END_UTC="$(date -u +%Y-%m-%dT%H:%M:%SZ)"
if [[ "$PYTHON_RC" -eq 0 ]]; then
    PYTHON_STATUS="exit_zero"
else
    PYTHON_STATUS="nonzero_exit"
fi
printf 'python_contract_tests\t%s\t%s\t%s\t%s\t%s\t%s\t%s\tFakeSlurm and fake RSS telemetry contracts; no scheduler or physical calculation\n' \
	"$PYTHON_STATUS" "$PYTHON_RC" "$PYTHON_START_UTC" "$PYTHON_END_UTC" \
	"$N8_DEPLOYMENT_ID" "$N8_SOURCE_MANIFEST_SHA256" "$N8_BASE_COMMIT" >> "$RUN_DIR/status.tsv"

if [[ "$STAGE_RC" -ne 0 ]]; then
	FINAL_RC="$STAGE_RC"
elif [[ "$ROBUST_RC" -ne 0 ]]; then
	FINAL_RC="$ROBUST_RC"
else
	FINAL_RC="$PYTHON_RC"
fi
printf '[%s] main Julia suite exit code=%s; robust Julia suite exit code=%s; Python suite exit code=%s; output_root=%s\n' \
	"$PYTHON_END_UTC" "$STAGE_RC" "$ROBUST_RC" "$PYTHON_RC" "$RUN_DIR"
exit "$FINAL_RC"
