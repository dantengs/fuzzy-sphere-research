#!/usr/bin/env bash
#SBATCH --job-name=dqcp-dmrg
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --hint=nomultithread
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --output=dqcp-dmrg-%j.out
#SBATCH --error=dqcp-dmrg-%j.err

# Prepared submission entry point; no Pkg.add/instantiate or automatic staging.
# After a separate dependency preflight, from the isolated project directory:
#   sbatch scripts/run_cluster.sbatch pilot_N8.toml
# Resource directives can be overridden with sbatch --cpus-per-task/--mem/--time.
# DQCP_ROOT, JULIA, JULIA_PROJECT, JULIA_DEPOT_PATH, NUM_THREADS, DQCP_OUT,
# BLAS_NUM_THREADS and DQCP_CONFIG may be supplied explicitly in the environment.
set -euo pipefail

die() { printf 'DQCP_CLUSTER_ERROR: %s\n' "$*" >&2; exit 2; }
[[ -n "${SLURM_JOB_ID:-}" ]] || die 'Use sbatch; do not calculate on a login node.'

DQCP_ROOT="${DQCP_ROOT:-/nfs/work/researcher/dqcp_dmrg/v0.0.1}"
[[ -d "$DQCP_ROOT" ]] || die "Missing isolated project: $DQCP_ROOT"
DQCP_ROOT="$(cd "$DQCP_ROOT" && pwd -P)"
JULIA="${JULIA:-/cluster/releases/current/software/julia/1.11.7/bin/julia}"
[[ -x "$JULIA" ]] || die "Julia executable unavailable: $JULIA"
export JULIA_PROJECT="${JULIA_PROJECT:-$DQCP_ROOT}"
[[ -f "$JULIA_PROJECT/Project.toml" ]] || die 'JULIA_PROJECT must be a project directory.'
isolated_depot="$(dirname "$DQCP_ROOT")/depot"
fallback_depots=/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot:/nfs/work/researcher/Zhou_v0.0.1/depot
export JULIA_DEPOT_PATH="${JULIA_DEPOT_PATH:-$isolated_depot:$fallback_depots}"
first_depot="$(realpath -m -- "${JULIA_DEPOT_PATH%%:*}")"
[[ "$first_depot" = "$isolated_depot" ]] || \
    die 'The first depot must be the isolated version-parent/depot, to keep all cache writes independent.'
export JULIA_LOAD_PATH='@:@stdlib'
export JULIA_PKG_PRECOMPILE_AUTO=0
export JULIA_PKG_OFFLINE=true
export NUM_THREADS="${NUM_THREADS:-${SLURM_CPUS_PER_TASK:-16}}"
[[ "$NUM_THREADS" =~ ^[1-9][0-9]*$ ]] || die 'NUM_THREADS must be a positive integer.'
(( NUM_THREADS <= ${SLURM_CPUS_PER_TASK:-16} )) || die 'NUM_THREADS exceeds allocated Slurm CPUs.'
export JULIA_NUM_THREADS="$NUM_THREADS"
export BLAS_NUM_THREADS="${BLAS_NUM_THREADS:-1}"
[[ "$BLAS_NUM_THREADS" =~ ^[1-9][0-9]*$ ]] || die 'BLAS_NUM_THREADS must be positive.'
export OPENBLAS_NUM_THREADS="$BLAS_NUM_THREADS"
export MKL_NUM_THREADS="$BLAS_NUM_THREADS"
export OMP_NUM_THREADS=1

config="${1:-${DQCP_CONFIG:-}}"
[[ -n "$config" ]] || die 'Usage: sbatch scripts/run_cluster.sbatch config.toml'
[[ "$config" = /* ]] || config="$DQCP_ROOT/$config"
[[ -f "$config" ]] || die "Configuration missing: $config"
config_name="$(basename "$config" .toml)"
out="${DQCP_OUT:-$DQCP_ROOT/results/${config_name}_job${SLURM_JOB_ID}}"
[[ "$out" = /* ]] || out="$DQCP_ROOT/$out"
out="$(realpath -m -- "$out")"
case "$out" in
    "$DQCP_ROOT/results/"*) ;;
    *) die 'DQCP_OUT must be under the isolated DQCP_ROOT/results directory.' ;;
esac
[[ ! -e "$out/config.resolved.toml" ]] || die "Output already has a resolved configuration: $out"
mkdir -p "$out"
out="$(cd "$out" && pwd -P)"
case "$out" in "$DQCP_ROOT/results/"*) ;; *) die 'Resolved output escapes the isolated results directory.' ;; esac
exec > >(tee -a "$out/run.log") 2>&1
printf 'START=%s HOST=%s JOB=%s CPUS=%s THREADS=%s\n' \
    "$(date -u +%FT%TZ)" "$(hostname)" "$SLURM_JOB_ID" "${SLURM_CPUS_PER_TASK:-unset}" "$NUM_THREADS"
printf 'PROJECT=%s\nDEPOT=%s\nCONFIG_SOURCE=%s\nOUT=%s\n' \
    "$JULIA_PROJECT" "$JULIA_DEPOT_PATH" "$config" "$out"
trap 'status=$?; printf "END=%s EXIT=%s\n" "$(date -u +%FT%TZ)" "$status"' EXIT

cd "$DQCP_ROOT"
# Resolve the output path on this machine so a config copied from Windows is
# portable. Preserve the complete source config alongside the resolved version.
# No project resolution or package installation occurs in this entry point.
"$JULIA" --startup-file=no --project="$JULIA_PROJECT" --threads=1 -e '
    using TOML
    p = TOML.parsefile(Base.active_project())
    get(p, "name", "") == "DQCPDMRG" || error("JULIA_PROJECT is not DQCPDMRG")
    for name in ("FuzzifiED", "ITensors", "ITensorMPS")
        Base.find_package(name) === nothing && error("Missing dependency $name; prepare the isolated depot before submission")
    end
    using DQCPDMRG, FuzzifiED, ITensors, ITensorMPS
    pkgversion(FuzzifiED) == v"1.3.0" || error("Expected frozen FuzzifiED 1.3.0")
    println("VERSIONS Julia=", VERSION, " FuzzifiED=", pkgversion(FuzzifiED),
            " ITensors=", pkgversion(ITensors), " ITensorMPS=", pkgversion(ITensorMPS))
    config, out = ARGS
    cfg = TOML.parsefile(config)
    cfg["out"] = out
    cfg["blas_threads"] = parse(Int, ENV["BLAS_NUM_THREADS"])
    cp(config, joinpath(out, "config.source.toml"))
    open(joinpath(out, "config.resolved.toml"), "w") do io
        TOML.print(io, cfg; sorted=true)
    end
' "$config" "$out"

sha256sum Project.toml Manifest.toml src/*.jl scripts/run.jl scripts/run_cluster.sbatch \
    > "$out/source_sha256.txt"
"$JULIA" --startup-file=no --project="$JULIA_PROJECT" --threads="$NUM_THREADS" \
    "$DQCP_ROOT/scripts/run.jl" "$out/config.resolved.toml"
