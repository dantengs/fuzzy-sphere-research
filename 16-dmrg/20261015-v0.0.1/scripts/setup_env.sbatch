#!/usr/bin/env bash
#SBATCH --job-name=dqcp-env
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --hint=nomultithread
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#SBATCH --output=/nfs/work/researcher/dqcp_dmrg/v0.0.1/setup-%j.out
#SBATCH --error=/nfs/work/researcher/dqcp_dmrg/v0.0.1/setup-%j.err
set -euo pipefail
[[ -n "${SLURM_JOB_ID:-}" ]] || { echo 'Submit this environment preparation with sbatch.' >&2; exit 2; }
BASE=/nfs/work/researcher/dqcp_dmrg/v0.0.1
JULIA=/cluster/releases/current/software/julia/1.11.7/bin/julia
export JULIA_PROJECT="$BASE"
export JULIA_DEPOT_PATH=/nfs/work/researcher/dqcp_dmrg/depot:/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot:/nfs/work/researcher/Zhou_v0.0.1/depot
export JULIA_LOAD_PATH='@:@stdlib'
export JULIA_NUM_THREADS=4
export JULIA_NUM_PRECOMPILE_TASKS=4
export JULIA_PKG_PRECOMPILE_AUTO=0
export JULIA_PKG_OFFLINE="${JULIA_PKG_OFFLINE:-false}"
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
cd "$BASE"
printf 'SETUP_START=%s HOST=%s JOB=%s\n' "$(date -u +%FT%TZ)" "$(hostname)" "$SLURM_JOB_ID"
sha256sum Project.toml Manifest.toml
timeout --signal=TERM 24m srun --cpu-bind=cores "$JULIA" --startup-file=no --threads=4 --project="$BASE" -e '
    using Pkg, SHA, TOML, Dates
    root = dirname(Base.active_project())
    manifest = joinpath(root, "Manifest.toml")
    project = joinpath(root, "Project.toml")
    digest(p) = bytes2hex(sha256(read(p)))
    before = (project=digest(project), manifest=digest(manifest))
    println("DEPOTS=", DEPOT_PATH)
    # No resolve/update: the transferred Manifest is the complete version lock.
    Pkg.instantiate(; verbose=true, update_registry=false, allow_autoprecomp=false)
    Pkg.precompile(["FuzzifiED", "ITensors", "ITensorMPS", "KrylovKit"]; strict=true)
    using FuzzifiED, ITensors, ITensorMPS, KrylovKit
    after = (project=digest(project), manifest=digest(manifest))
    before == after || error("Pkg changed the locked Project/Manifest")
    report = Dict{String,Any}(
        "passed" => true, "created_utc" => string(Dates.now(Dates.UTC)),
        "job_id" => ENV["SLURM_JOB_ID"], "julia_version" => string(VERSION),
        "project_sha256" => before.project, "manifest_sha256" => before.manifest,
        "depots" => DEPOT_PATH, "packages" => Dict{String,Any}())
    for mod in (FuzzifiED, ITensors, ITensorMPS, KrylovKit)
        report["packages"][string(nameof(mod))] = Dict(
            "version"=>string(pkgversion(mod)), "source"=>pathof(mod))
    end
    # Build a tiny MPO to verify the Linux native package and MPS extension.
    sites = siteinds("Fermion", 2)
    os = OpSum(); os += 1.0,"N",1; os += 1.0,"N",2
    h = MPO(os, sites)
    psi = MPS(sites, ["Occ", "Emp"])
    value = real(inner(psi, h, psi))
    abs(value-1) < 1e-12 || error("Tiny MPO expectation smoke test failed: $value")
    FuzzifiED.GetDenIntTerms(2, 4, [1.0])
    report["smoke_expectation"] = value
    open(joinpath(root, "setup_report.toml"), "w") do io
        TOML.print(io, report; sorted=true)
    end
    println("SETUP_PASS ", joinpath(root, "setup_report.toml"))
'
printf 'SETUP_END=%s\n' "$(date -u +%FT%TZ)"
