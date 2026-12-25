#!/usr/bin/env julia

"""Export all eight pre-Kimi N=8, q11 DQCP eigensectors as a reproducible baseline.

Run this script with the immutable pre-Kimi q11 snapshot project active, for example:

    julia --project=/path/to/pre_kimi_q11_snapshot_20260920 --threads="\$SLURM_CPUS_PER_TASK" \
      /path/to/kimi-ds-gemini/experiments/legacy_n8_q11_export.jl \
      --legacy-root=/path/to/pre_kimi_q11_snapshot_20260920 --outdir=/path/to/new-output

The command must run inside a Slurm job with `SLURM_JOB_ID`,
`SLURM_CPUS_PER_TASK`, `N8_CLUSTER_NAME=cluster-example`, and matching runtime
`SLURM_CLUSTER_NAME` / wrapper-captured `N8_SLURM_CONFIG_CLUSTER` values. The
matched Slurm name must be the audited internal name `bootstrapcluster`
(case-insensitive); `cluster-example` is not a Slurm cluster name. The adapter
imports the old source in a private module and
never writes below `legacy-root`. It starts with 48 solver states, publishes
at least 40 states through the first closed boundary energy cluster plus two
guards, and requests 16 more states only when that window is incomplete. It
repairs only closed same-label joint-degenerate clusters, and rechecks complete
H/L2/C2 actions and the full solver-window Gram. It publishes the CSV,
main/guard vectors, separate pre/post evidence, and checksummed v6 manifest
atomically; incomplete target boundaries fail closed.
"""

module LegacyN8Q11Exporter

using LinearAlgebra
using SHA
using Serialization
include(joinpath(@__DIR__, "n8_cluster_identity.jl"))
const JOINT_REFINEMENT_SOURCE_RELATIVE_PATH = "legacy_q11_joint_refinement.jl"
const JOINT_REFINEMENT_EVIDENCE_FILE = "q11_joint_refinement_evidence.jls"
include(joinpath(@__DIR__, JOINT_REFINEMENT_SOURCE_RELATIVE_PATH))

const SCHEMA_VERSION = "legacy-n8-q11-export/v6"
const SOURCE_RELATIVE_PATH = joinpath("dqcp_k_projection", "dqcp_k_projection.jl")
const SECTOR_CONTRACT_RELATIVE_PATH = joinpath("dqcp_analysis", "so5_dqcp_ope_block.jl")
const SECTOR_HELPER_RELATIVE_PATH = joinpath("dqcp_analysis", "so5_dqcp_ope.jl")
const EXPECTED_SOURCE_SHA256 = "93b82e44e3535d79b84d499df170dbf30f9bb0fe889f8d07afd970ea4256eecf"
const EXPECTED_SECTOR_CONTRACT_SHA256 = "f0304316f710da8f5462747f9ff4df056d1e19a9e3604bac3d2c6d1b5e0e4038"
const EXPECTED_SECTOR_HELPER_SHA256 = "d8c84d0b9d5523ef0edcbd2ba526275a6858d93ea29fbb96c380dc0d3f691a9f"
const EXPECTED_PROJECT_SHA256 = "906491b9a4c59e98a52164d177d81881e83320708455fa296b5aaa621e6d3514"
const EXPECTED_MANIFEST_SHA256 = "228112484b05f8c6b640bcd55a760b326263a76f82f3c331d4fae4af5e79a92d"
const AUDITED_SOURCE_COMMIT = "6cf69dcfa098160a646ac9f014f343f737becc12"
const REFERENCE_SPECTRUM_ORIGIN = "recomputed_from_frozen_pre_kimi_projection_source"
const SECTOR_BUILDER_METHOD = "sidecar_Basis(cfs11,[PH,X,Ry],qnf11)_using_hashed_WEIGHT11_SECTORS"
const LEGACY_CACHE_POLICY = "no_archived_sector_cache_loaded"

const Q11_SECTOR_CONTRACT = (
    (index=1, name="P+_X+_Ry+", tag="q11_P+_X+_Ry+", P=1, X=1, Ry=1, basis_dimension=261_498),
    (index=2, name="P+_X+_Ry-", tag="q11_P+_X+_Ry-", P=1, X=1, Ry=-1, basis_dimension=261_498),
    (index=3, name="P+_X-_Ry+", tag="q11_P+_X-_Ry+", P=1, X=-1, Ry=1, basis_dimension=258_638),
    (index=4, name="P+_X-_Ry-", tag="q11_P+_X-_Ry-", P=1, X=-1, Ry=-1, basis_dimension=258_638),
    (index=5, name="P-_X+_Ry+", tag="q11_P-_X+_Ry+", P=-1, X=1, Ry=1, basis_dimension=258_638),
    (index=6, name="P-_X+_Ry-", tag="q11_P-_X+_Ry-", P=-1, X=1, Ry=-1, basis_dimension=258_638),
    (index=7, name="P-_X-_Ry+", tag="q11_P-_X-_Ry+", P=-1, X=-1, Ry=1, basis_dimension=261_498),
    (index=8, name="P-_X-_Ry-", tag="q11_P-_X-_Ry-", P=-1, X=-1, Ry=-1, basis_dimension=261_498),
)

const MODEL_PARAMETERS = (
    nm=8,
    u0=1.0,
    v0=-0.8904,
    eig_tol=1e-9,
    ncv=0,
    minimum_states_per_sector=40,
    initial_solver_requested_states=48,
    maximum_solver_requested_states=160,
    minimum_guard_states=2,
    h_residual_tol=1e-7,
    l2_residual_tol=5e-7,
    c2_residual_tol=5e-7,
    gram_tol=1e-8,
    energy_cluster_tol=1e-8,
    l2_label_tol=1e-8,
    c2_label_tol=1e-8,
    vector_norm_tol=1e-8,
)

module LegacyDQCP
end

sha256_file(path::AbstractString) = open(path, "r") do io
    lowercase(bytes2hex(SHA.sha256(io)))
end

function parse_args(args)
    options = Dict{String,String}(
        "legacy-root" => get(ENV, "LEGACY_DQCP_ROOT", ""),
        "outdir" => "",
    )
    for arg in args
        startswith(arg, "--") || error("Unknown argument: $arg")
        pair = split(arg[3:end], '='; limit=2)
        length(pair) == 2 || error("Use --name=value syntax: $arg")
        haskey(options, pair[1]) || error("Unknown option --$(pair[1])")
        options[pair[1]] = pair[2]
    end
    isempty(options["legacy-root"]) && error(
        "Pass --legacy-root=/path/to/dqcp_reproduction or set LEGACY_DQCP_ROOT",
    )
    isempty(options["outdir"]) && error("Pass --outdir to a new output directory")
    root = realpath(options["legacy-root"])
    outdir = abspath(normpath(options["outdir"]))
    return (; root, outdir)
end

function path_is_within(path::AbstractString, root::AbstractString)
    relative = try
        relpath(path, root)
    catch
        return false
    end
    return relative == "." || !(
        relative == ".." || startswith(relative, "../") || startswith(relative, "..\\")
    )
end

function canonical_candidate(path::AbstractString)
    suffix = String[]
    probe = abspath(normpath(path))
    while !ispath(probe)
        parent = dirname(probe)
        parent == probe && error("Cannot resolve output path: $path")
        push!(suffix, basename(probe))
        probe = parent
    end
    resolved = realpath(probe)
    for component in reverse(suffix)
        resolved = joinpath(resolved, component)
    end
    return normpath(resolved)
end

function verify_inputs(root::AbstractString)
    project_path = joinpath(root, "Project.toml")
    manifest_path = joinpath(root, "Manifest.toml")
    source_path = joinpath(root, SOURCE_RELATIVE_PATH)
    sector_contract_path = joinpath(root, SECTOR_CONTRACT_RELATIVE_PATH)
    sector_helper_path = joinpath(root, SECTOR_HELPER_RELATIVE_PATH)
    joint_refinement_path = joinpath(@__DIR__, JOINT_REFINEMENT_SOURCE_RELATIVE_PATH)
    isfile(project_path) || error("Missing legacy project: $project_path")
    isfile(manifest_path) || error("Missing legacy manifest: $manifest_path")
    isfile(source_path) || error("Missing legacy source: $source_path")
    isfile(sector_contract_path) || error("Missing frozen q11 sector contract: $sector_contract_path")
    isfile(sector_helper_path) || error("Missing q11 sector-contract include: $sector_helper_path")
    isfile(joint_refinement_path) || error("Missing q11 joint-refinement sidecar: $joint_refinement_path")

    active_project = Base.active_project()
    active_project === nothing && error("No active Julia project")
    normpath(abspath(active_project)) == normpath(abspath(project_path)) || error(
        "Active project must be the legacy dqcp_reproduction Project.toml; got $active_project",
    )

    project_sha = sha256_file(project_path)
    source_sha = sha256_file(source_path)
    sector_contract_sha = sha256_file(sector_contract_path)
    sector_helper_sha = sha256_file(sector_helper_path)
    joint_refinement_sha = sha256_file(joint_refinement_path)
    exporter_sha = sha256_file(@__FILE__)
    project_sha == EXPECTED_PROJECT_SHA256 || error(
        "Legacy Project.toml SHA256 mismatch: expected $EXPECTED_PROJECT_SHA256, got $project_sha",
    )
    source_sha == EXPECTED_SOURCE_SHA256 || error(
        "Legacy source SHA256 mismatch: expected $EXPECTED_SOURCE_SHA256, got $source_sha",
    )
    sector_contract_sha == EXPECTED_SECTOR_CONTRACT_SHA256 || error(
        "Frozen q11 sector contract SHA256 mismatch: expected $EXPECTED_SECTOR_CONTRACT_SHA256, got $sector_contract_sha",
    )
    sector_helper_sha == EXPECTED_SECTOR_HELPER_SHA256 || error(
        "Frozen q11 sector-contract include SHA256 mismatch: expected $EXPECTED_SECTOR_HELPER_SHA256, got $sector_helper_sha",
    )

    actual_manifest_sha = sha256_file(manifest_path)
    actual_manifest_sha == EXPECTED_MANIFEST_SHA256 || error(
        "Legacy Manifest.toml SHA256 mismatch: expected frozen baseline $EXPECTED_MANIFEST_SHA256, got $actual_manifest_sha",
    )
    return (; project_path, manifest_path, source_path, sector_contract_path,
        sector_helper_path, project_sha, source_sha, sector_contract_sha,
        sector_helper_sha, joint_refinement_path, joint_refinement_sha,
        exporter_sha, actual_manifest_sha)
end

function verify_cluster_allocation()
    identity = N8ClusterIdentity.clusterseu_runtime_identity(ENV)

    raw_cpus = strip(get(ENV, "SLURM_CPUS_PER_TASK", ""))
    isempty(raw_cpus) && error("SLURM_CPUS_PER_TASK is required to set the solver thread budget")
    num_th = tryparse(Int, raw_cpus)
    num_th === nothing && error("SLURM_CPUS_PER_TASK must be a positive integer; got '$raw_cpus'")
    num_th >= 1 || error("SLURM_CPUS_PER_TASK must be positive; got $num_th")
    runtime_threads = Base.Threads.nthreads()
    runtime_threads == num_th || error(
        "Julia active thread count ($runtime_threads) must equal Slurm CPUs per task ($num_th); launch Julia with --threads=$num_th",
    )
    return (; cluster_name=identity.cluster_name,
        slurm_cluster_name=identity.slurm_cluster_name,
        slurm_config_cluster_name=identity.slurm_config_cluster_name,
        job_id=identity.job_id, num_th, runtime_threads)
end

function validate_output_location(outdir::AbstractString, legacy_root::AbstractString)
    ispath(outdir) && error("Refusing to overwrite existing output path: $outdir")
    resolved_outdir = canonical_candidate(outdir)
    path_is_within(resolved_outdir, legacy_root) && error(
        "Output must be outside legacy-root to keep the old repository read-only",
    )
    return nothing
end

function verify_level(level, sector_name::AbstractString, expected_index::Int,
                      nstates::Int, basis_dimension::Int)
    level.index == expected_index || error(
        "$sector_name returned non-contiguous index $(level.index), expected $expected_index",
    )
    all(isfinite, (level.energy, level.l2, level.c2, level.h_residual,
                   level.l2_residual, level.c2_residual)) || error(
        "$sector_name state $expected_index has non-finite diagnostics",
    )
    isfinite(level.ell) || error("$sector_name state $expected_index has non-finite ell")
    level.ell >= 0 || error("$sector_name state $expected_index has unquantized ell=$(level.ell)")
    level.h_residual <= MODEL_PARAMETERS.h_residual_tol || error(
        "$sector_name state $expected_index exceeds the legacy H-residual limit",
    )
    level.l2_residual <= MODEL_PARAMETERS.l2_residual_tol || error(
        "$sector_name state $expected_index exceeds the legacy L2-residual limit",
    )
    level.c2_residual <= MODEL_PARAMETERS.c2_residual_tol || error(
        "$sector_name state $expected_index exceeds the legacy C2-residual limit",
    )
    vector = level.state
    length(vector) == basis_dimension || error(
        "$sector_name state $expected_index has vector length $(length(vector)); expected $basis_dimension",
    )
    all(isfinite, vector) || error("$sector_name state $expected_index has non-finite vector entries")
    state_norm = norm(vector)
    isfinite(state_norm) && isapprox(state_norm, 1.0; atol=1e-8, rtol=0) || error(
        "$sector_name state $expected_index is not normalized (norm=$state_norm)",
    )
    return state_norm
end

function collect_sectors(workspace, num_th::Int)
    results = NamedTuple[]
    for sector_spec in Q11_SECTOR_CONTRACT
        minimum_state_count = MODEL_PARAMETERS.minimum_states_per_sector
        solver_state_count = MODEL_PARAMETERS.initial_solver_requested_states
        basis = LegacyDQCP.FuzzifiED.Basis(
            workspace.cfs11,
            [sector_spec.P, sector_spec.X, sector_spec.Ry],
            workspace.qnf11,
        )
        sector = (tag=sector_spec.tag, basis=basis)
        basis.dim == sector_spec.basis_dimension || error(
            "$(sector_spec.name) basis dimension changed: $(basis.dim), expected $(sector_spec.basis_dimension)",
        )
        hmat = nothing
        l2mat = nothing
        c2mat = nothing
        local levels, diagnostics, refined
        while true
            levels, diagnostics = LegacyDQCP.diagonalize_sector(
                sector,
                workspace.h_terms,
                workspace.l2_terms,
                workspace.c2_terms,
                solver_state_count;
                eig_tol=MODEL_PARAMETERS.eig_tol,
                ncv=MODEL_PARAMETERS.ncv,
                num_th=num_th,
            )
            length(levels) == solver_state_count || error(
                "$(sector_spec.name) returned $(length(levels)) solver states; expected $solver_state_count",
            )
            diagnostics.tag == sector.tag || error("$(sector_spec.name) diagnostic tag does not match its sector")
            diagnostics.basis_dimension == sector_spec.basis_dimension || error(
                "$(sector_spec.name) diagnostic basis dimension changed",
            )
            diagnostics.state_count == solver_state_count || error("$(sector_spec.name) diagnostic state count mismatch")
            expected_ncv = min(max(2 * solver_state_count, solver_state_count + 12), sector_spec.basis_dimension)
            diagnostics.ncv == expected_ncv || error(
                "$(sector_spec.name) effective Krylov dimension $(diagnostics.ncv) != expected $expected_ncv",
            )

            # Build the complete frozen operators once for this sector. They
            # are reused if only the eigensolver window must be enlarged.
            if hmat === nothing
                GC.gc()
                hmat = LegacyDQCP.FuzzifiED.OpMat(
                    LegacyDQCP.FuzzifiED.Operator(sector.basis, workspace.h_terms);
                    num_th=num_th, disp_std=false,
                )
                l2mat = LegacyDQCP.FuzzifiED.OpMat(
                    LegacyDQCP.FuzzifiED.Operator(sector.basis, workspace.l2_terms);
                    num_th=num_th, disp_std=false,
                )
                c2mat = LegacyDQCP.FuzzifiED.OpMat(
                    LegacyDQCP.FuzzifiED.Operator(sector.basis, workspace.c2_terms);
                    num_th=num_th, disp_std=false,
                )
            end

            try
                refined = LegacyQ11JointRefinement.refine_sector(
                    levels,
                    vector -> hmat * vector,
                    vector -> l2mat * vector,
                    vector -> c2mat * vector;
                    target_states=minimum_state_count,
                    minimum_guard_states=MODEL_PARAMETERS.minimum_guard_states,
                    energy_cluster_tol=MODEL_PARAMETERS.energy_cluster_tol,
                    l2_label_tol=MODEL_PARAMETERS.l2_label_tol,
                    c2_label_tol=MODEL_PARAMETERS.c2_label_tol,
                    h_residual_tol=MODEL_PARAMETERS.h_residual_tol,
                    l2_residual_tol=MODEL_PARAMETERS.l2_residual_tol,
                    c2_residual_tol=MODEL_PARAMETERS.c2_residual_tol,
                    gram_tol=MODEL_PARAMETERS.gram_tol,
                    vector_norm_tol=MODEL_PARAMETERS.vector_norm_tol,
                )
                break
            catch err
                err isa LegacyQ11JointRefinement.WindowIncomplete || rethrow()
                reason = sprint(showerror, err)
                if solver_state_count >= MODEL_PARAMETERS.maximum_solver_requested_states
                    println(stderr,
                        "q11 window incomplete at maximum: sector=$(sector_spec.name) requested_states=$solver_state_count reason=$(reason)")
                    flush(stderr)
                    rethrow()
                end
                next_solver_state_count = min(solver_state_count + 16,
                    MODEL_PARAMETERS.maximum_solver_requested_states)
                println(stderr,
                    "q11 window incomplete; extending request: sector=$(sector_spec.name) requested_states=$solver_state_count reason=$(reason) next_requested_states=$next_solver_state_count")
                flush(stderr)
                solver_state_count = next_solver_state_count
                levels = nothing
                diagnostics = nothing
                GC.gc()
            end
        end

        all_levels = refined.levels
        length(all_levels) == solver_state_count ||
            error("$(sector_spec.name) refinement changed the solver state count")
        norms = [verify_level(level, sector_spec.name, i, solver_state_count,
            sector_spec.basis_dimension) for (i, level) in enumerate(all_levels)]
        energies = Float64[level.energy for level in all_levels]
        issorted(energies) || error("$(sector_spec.name) energies are not sorted ascending")
        main_levels = refined.target_levels
        guard_levels = refined.guard_levels
        published_state_count = length(main_levels)
        published_state_count >= minimum_state_count || error(
            "$(sector_spec.name) published $published_state_count states; minimum is $minimum_state_count",
        )
        length(main_levels) == refined.window.published_states || error(
            "$(sector_spec.name) target-window evidence disagrees with its published states",
        )
        length(guard_levels) >= MODEL_PARAMETERS.minimum_guard_states || error(
            "$(sector_spec.name) has too few guard states after its closed target cluster",
        )
        main_norms = norms[1:published_state_count]
        main_vectors = hcat((level.state for level in main_levels)...)
        main_gram = main_vectors' * main_vectors
        main_gram_defect = maximum(abs, main_gram -
            Matrix{eltype(main_gram)}(I, published_state_count, published_state_count))
        max_h_residual_main = maximum(level.h_residual for level in main_levels)
        max_l2_residual_main = maximum(level.l2_residual for level in main_levels)
        max_c2_residual_main = maximum(level.c2_residual for level in main_levels)
        post_max_h_residual = maximum(level.h_residual for level in all_levels)
        post_max_l2_residual = maximum(level.l2_residual for level in all_levels)
        post_max_c2_residual = maximum(level.c2_residual for level in all_levels)
        post_diagnostics = merge(diagnostics, (; max_h_residual=max_h_residual_main))
        push!(results, (
            index=sector_spec.index,
            name=sector_spec.name,
            tag=String(sector.tag),
            P=sector_spec.P,
            X=sector_spec.X,
            Ry=sector_spec.Ry,
            basis_dimension=Int(sector.basis.dim),
            minimum_states=minimum_state_count,
            requested_states=published_state_count,
            solver_requested_states=solver_state_count,
            published_states=published_state_count,
            guard_state_count=length(guard_levels),
            effective_ncv=Int(diagnostics.ncv),
            solver_diagnostics=diagnostics,
            diagnostics=post_diagnostics,
            levels=main_levels,
            guard_levels,
            all_levels,
            norms=main_norms,
            norm_max_abs_deviation=maximum(abs.(main_norms .- 1.0)),
            post_full_norm_max_abs_deviation=maximum(abs.(norms .- 1.0)),
            max_h_residual=max_h_residual_main,
            max_l2_residual=max_l2_residual_main,
            max_c2_residual=max_c2_residual_main,
            post_max_h_residual,
            post_max_l2_residual,
            post_max_c2_residual,
            gram_max_abs_deviation=main_gram_defect,
            post_full_gram_max_abs_deviation=refined.post_full_gram_max_abs_deviation,
            post_full_gram_frobenius_defect=refined.post_full_gram_frobenius_defect,
            pre_full_gram_max_abs_deviation=refined.pre_full_gram_max_abs_deviation,
            pre_full_gram_frobenius_defect=refined.pre_full_gram_frobenius_defect,
            target_window=refined.window,
            refinement_evidence=refined.evidence,
        ))
    end
    length(results) == length(Q11_SECTOR_CONTRACT) == 8 ||
        error("Expected exactly eight q11 PH×X×Ry sectors")
    return results
end

csv_quote(value) = "\"" * replace(string(value), "\"" => "\"\"") * "\""

function write_csv(io::IO, spec, sectors)
    println(io, "model_id,N,u0,v0,sector_index,sector,sector_tag,P,X,Ry,index,basis_dimension,energy,ell,L2,C2,H_residual,L2_residual,C2_residual,vector_norm")
    for sector in sectors
        for (i, level) in enumerate(sector.levels)
            fields = (
                csv_quote(spec.model_id),
                string(spec.nm),
                repr(Float64(spec.u0)),
                repr(Float64(spec.v0)),
                string(sector.index),
                csv_quote(sector.name),
                csv_quote(sector.tag),
                string(sector.P),
                string(sector.X),
                string(sector.Ry),
                string(level.index),
                string(sector.basis_dimension),
                repr(Float64(level.energy)),
                string(level.ell),
                repr(Float64(level.l2)),
                repr(Float64(level.c2)),
                repr(Float64(level.h_residual)),
                repr(Float64(level.l2_residual)),
                repr(Float64(level.c2_residual)),
                repr(Float64(sector.norms[i])),
            )
            println(io, join(fields, ','))
        end
    end
end

function atomic_write(writer::Function, path::AbstractString; mode="w")
    temporary = string(path, ".tmp")
    open(temporary, mode) do io
        writer(io)
        flush(io)
    end
    mv(temporary, path)
    return path
end

clean_tsv(value) = replace(string(value), '\t' => ' ', '\r' => ' ', '\n' => ' ')

function write_manifest(io::IO, records::Vector{Pair{String,String}})
    println(io, "key\tvalue")
    for (key, value) in records
        println(io, clean_tsv(key), '\t', clean_tsv(value))
    end
end

function vector_payload(spec, root::AbstractString, hashes, sectors, allocation)
    payload_sectors = map(sectors) do sector
        states = map(sector.levels) do level
            (
                index=Int(level.index),
                energy=Float64(level.energy),
                vector=Vector{Float64}(level.state),
            )
        end
        guard_states = map(sector.guard_levels) do level
            (
                index=Int(level.index),
                energy=Float64(level.energy),
                ell=Int(level.ell),
                l2=Float64(level.l2),
                c2=Float64(level.c2),
                h_residual=Float64(level.h_residual),
                l2_residual=Float64(level.l2_residual),
                c2_residual=Float64(level.c2_residual),
                vector_norm=Float64(level.vector_norm),
                vector=Vector{Float64}(level.state),
            )
        end
        (
            name=sector.name,
            index=sector.index,
            tag=sector.tag,
            P=sector.P,
            X=sector.X,
            Ry=sector.Ry,
            basis_dimension=sector.basis_dimension,
            minimum_states=sector.minimum_states,
            requested_states=sector.requested_states,
            published_states=sector.published_states,
            solver_requested_states=sector.solver_requested_states,
            effective_ncv=sector.effective_ncv,
            guard_state_count=sector.guard_state_count,
            target_window=sector.target_window,
            states=states,
            guard_states,
            pre_full_gram_max_abs_deviation=sector.pre_full_gram_max_abs_deviation,
            pre_full_gram_frobenius_defect=sector.pre_full_gram_frobenius_defect,
            post_full_gram_max_abs_deviation=sector.post_full_gram_max_abs_deviation,
            post_full_gram_frobenius_defect=sector.post_full_gram_frobenius_defect,
        )
    end
    return (
        schema_version=SCHEMA_VERSION,
        model=(
            model_id=String(spec.model_id),
            nm=Int(spec.nm),
            nf=Int(spec.nf),
            ne=Int(spec.ne),
            u0=Float64(spec.u0),
            v0=Float64(spec.v0),
        ),
        request=(
            eig_tol=MODEL_PARAMETERS.eig_tol,
            ncv=MODEL_PARAMETERS.ncv,
            num_th=allocation.num_th,
            minimum_states_per_sector=MODEL_PARAMETERS.minimum_states_per_sector,
            initial_solver_requested_states=MODEL_PARAMETERS.initial_solver_requested_states,
            maximum_solver_requested_states=MODEL_PARAMETERS.maximum_solver_requested_states,
            minimum_guard_states=MODEL_PARAMETERS.minimum_guard_states,
            sector_count=length(Q11_SECTOR_CONTRACT),
            total_state_count=sum(sector.published_states for sector in sectors),
            solver_total_state_count=sum(sector.solver_requested_states for sector in sectors),
        ),
        provenance=(
            legacy_root=root,
            source_relative_path=SOURCE_RELATIVE_PATH,
            sector_contract_relative_path=SECTOR_CONTRACT_RELATIVE_PATH,
            sector_helper_relative_path=SECTOR_HELPER_RELATIVE_PATH,
            reference_spectrum_origin=REFERENCE_SPECTRUM_ORIGIN,
            sector_builder_method=SECTOR_BUILDER_METHOD,
            legacy_cache_policy=LEGACY_CACHE_POLICY,
            source_commit=AUDITED_SOURCE_COMMIT,
            source_sha256=hashes.source_sha,
            sector_contract_sha256=hashes.sector_contract_sha,
            sector_helper_sha256=hashes.sector_helper_sha,
            project_sha256=hashes.project_sha,
            manifest_sha256=hashes.actual_manifest_sha,
            julia_version=string(VERSION),
            fuzzified_version=string(Base.pkgversion(LegacyDQCP.FuzzifiED)),
            cluster_name=allocation.cluster_name,
            slurm_cluster_name=allocation.slurm_cluster_name,
            slurm_config_cluster_name=allocation.slurm_config_cluster_name,
            slurm_job_id=allocation.job_id,
            slurm_cpus_per_task=allocation.num_th,
        ),
        postprocessing=(
            joint_refinement_version=LegacyQ11JointRefinement.REFINEMENT_VERSION,
            joint_refinement_source_relative_path=JOINT_REFINEMENT_SOURCE_RELATIVE_PATH,
            joint_refinement_source_sha256=hashes.joint_refinement_sha,
            exporter_source_sha256=hashes.exporter_sha,
        ),
        sectors=payload_sectors,
    )
end

function joint_refinement_evidence_payload(spec, hashes, sectors, allocation)
    sector_records = map(sectors) do sector
        (
            name=sector.name,
            index=sector.index,
            minimum_states=sector.minimum_states,
            basis_dimension=sector.basis_dimension,
            solver_requested_states=sector.solver_requested_states,
            published_states=sector.published_states,
            effective_ncv=sector.effective_ncv,
            guard_state_count=sector.guard_state_count,
            target_window=sector.target_window,
            full_action_maxima=(
                H=sector.post_max_h_residual,
                L2=sector.post_max_l2_residual,
                C2=sector.post_max_c2_residual,
            ),
            pre_post=sector.refinement_evidence,
        )
    end
    return (
        schema_version=LegacyQ11JointRefinement.EVIDENCE_SCHEMA_VERSION,
        model=(
            model_id=String(spec.model_id),
            nm=Int(spec.nm),
            nf=Int(spec.nf),
            ne=Int(spec.ne),
            u0=Float64(spec.u0),
            v0=Float64(spec.v0),
        ),
        source_provenance=(
            legacy_source_commit=AUDITED_SOURCE_COMMIT,
            legacy_source_relative_path=SOURCE_RELATIVE_PATH,
            legacy_source_sha256=hashes.source_sha,
            sector_contract_relative_path=SECTOR_CONTRACT_RELATIVE_PATH,
            sector_contract_sha256=hashes.sector_contract_sha,
            sector_helper_relative_path=SECTOR_HELPER_RELATIVE_PATH,
            sector_helper_sha256=hashes.sector_helper_sha,
            legacy_project_sha256=hashes.project_sha,
            legacy_manifest_sha256=hashes.actual_manifest_sha,
        ),
        postprocess_provenance=(
            joint_refinement_version=LegacyQ11JointRefinement.REFINEMENT_VERSION,
            joint_refinement_source_relative_path=JOINT_REFINEMENT_SOURCE_RELATIVE_PATH,
            joint_refinement_source_sha256=hashes.joint_refinement_sha,
            exporter_source_sha256=hashes.exporter_sha,
            julia_version=string(VERSION),
            cluster_name=allocation.cluster_name,
            slurm_job_id=allocation.job_id,
        ),
        solver_request=(
            minimum_states_per_sector=MODEL_PARAMETERS.minimum_states_per_sector,
            initial_solver_requested_states=MODEL_PARAMETERS.initial_solver_requested_states,
            maximum_solver_requested_states=MODEL_PARAMETERS.maximum_solver_requested_states,
            minimum_guard_states=MODEL_PARAMETERS.minimum_guard_states,
            sector_count=length(Q11_SECTOR_CONTRACT),
            total_state_count=sum(sector.published_states for sector in sectors),
            solver_total_state_count=sum(sector.solver_requested_states for sector in sectors),
        ),
        sectors=sector_records,
    )
end

function publish_output(outdir::AbstractString, root::AbstractString, spec, sectors, hashes, allocation)
    parent = dirname(outdir)
    mkpath(parent)
    stage = mktempdir(parent; prefix=".legacy-n8-q11-stage-")
    try
        csv_path = joinpath(stage, "q11_states.csv")
        payload_path = joinpath(stage, "q11_vectors.jls")
        evidence_path = joinpath(stage, JOINT_REFINEMENT_EVIDENCE_FILE)
        manifest_path = joinpath(stage, "manifest.tsv")

        atomic_write(csv_path) do io
            write_csv(io, spec, sectors)
        end
        payload = vector_payload(spec, root, hashes, sectors, allocation)
        atomic_write(payload_path; mode="w") do io
            serialize(io, payload)
        end
        refinement_evidence = joint_refinement_evidence_payload(spec, hashes, sectors, allocation)
        atomic_write(evidence_path; mode="w") do io
            serialize(io, refinement_evidence)
        end
        csv_sha = sha256_file(csv_path)
        payload_sha = sha256_file(payload_path)
        evidence_sha = sha256_file(evidence_path)

        records = Pair{String,String}[
            "schema_version" => SCHEMA_VERSION,
            "export_status" => "complete",
            "model_id" => String(spec.model_id),
            "N" => string(MODEL_PARAMETERS.nm),
            "nf" => string(spec.nf),
            "ne" => string(spec.ne),
            "u0" => repr(MODEL_PARAMETERS.u0),
            "v0" => repr(MODEL_PARAMETERS.v0),
            "eig_tol" => repr(MODEL_PARAMETERS.eig_tol),
            "ncv_requested" => string(MODEL_PARAMETERS.ncv),
            "num_th" => string(allocation.num_th),
            "julia_threads" => string(allocation.runtime_threads),
            "blas_threads" => string(LinearAlgebra.BLAS.get_num_threads()),
            "cluster_name" => allocation.cluster_name,
            "slurm_cluster_name" => allocation.slurm_cluster_name,
            "slurm_config_cluster_name" => allocation.slurm_config_cluster_name,
            "slurm_job_id" => allocation.job_id,
            "slurm_cpus_per_task" => string(allocation.num_th),
            "julia_version" => string(VERSION),
            "FuzzifiED_version" => string(Base.pkgversion(LegacyDQCP.FuzzifiED)),
            "source_commit" => AUDITED_SOURCE_COMMIT,
            "source_path" => SOURCE_RELATIVE_PATH,
            "source_sha256" => hashes.source_sha,
            "sector_contract_path" => SECTOR_CONTRACT_RELATIVE_PATH,
            "sector_helper_relative_path" => SECTOR_HELPER_RELATIVE_PATH,
            "project_sha256" => hashes.project_sha,
            "manifest_sha256" => hashes.actual_manifest_sha,
            "sector_contract_sha256" => hashes.sector_contract_sha,
            "sector_helper_sha256" => hashes.sector_helper_sha,
            "reference_spectrum_origin" => REFERENCE_SPECTRUM_ORIGIN,
            "sector_builder_method" => SECTOR_BUILDER_METHOD,
            "legacy_cache_policy" => LEGACY_CACHE_POLICY,
            "csv_file" => "q11_states.csv",
            "csv_sha256" => csv_sha,
            "vector_payload_file" => "q11_vectors.jls",
            "vector_payload_sha256" => payload_sha,
            "joint_refinement_evidence_file" => JOINT_REFINEMENT_EVIDENCE_FILE,
            "joint_refinement_evidence_sha256" => evidence_sha,
            "joint_refinement_version" => LegacyQ11JointRefinement.REFINEMENT_VERSION,
            "joint_refinement_source_relative_path" => JOINT_REFINEMENT_SOURCE_RELATIVE_PATH,
            "joint_refinement_source_sha256" => hashes.joint_refinement_sha,
            "exporter_source_sha256" => hashes.exporter_sha,
            "sector_count" => string(length(Q11_SECTOR_CONTRACT)),
            "minimum_states_per_sector" => string(MODEL_PARAMETERS.minimum_states_per_sector),
            "initial_solver_requested_states" => string(MODEL_PARAMETERS.initial_solver_requested_states),
            "maximum_solver_requested_states" => string(MODEL_PARAMETERS.maximum_solver_requested_states),
            "minimum_guard_states" => string(MODEL_PARAMETERS.minimum_guard_states),
            "total_state_count" => string(sum(sector.published_states for sector in sectors)),
            "solver_total_state_count" => string(sum(sector.solver_requested_states for sector in sectors)),
        ]
        for sector in sectors
            prefix = "sector.$(sector.name)."
            append!(records, Pair{String,String}[
                prefix * "index" => string(sector.index),
                prefix * "tag" => sector.tag,
                prefix * "P" => string(sector.P),
                prefix * "X" => string(sector.X),
                prefix * "Ry" => string(sector.Ry),
                prefix * "basis_dimension" => string(sector.basis_dimension),
                prefix * "minimum_states" => string(sector.minimum_states),
                prefix * "states" => string(sector.requested_states),
                prefix * "published_states" => string(sector.published_states),
                prefix * "solver_requested_states" => string(sector.solver_requested_states),
                prefix * "guard_states" => string(sector.guard_state_count),
                prefix * "guard_state_count" => string(sector.guard_state_count),
                prefix * "effective_ncv" => string(sector.effective_ncv),
                prefix * "boundary_cluster_start" => string(sector.target_window.boundary_cluster_start),
                prefix * "boundary_cluster_end" => string(sector.target_window.boundary_cluster_end),
                prefix * "boundary_cluster_size" => string(sector.target_window.boundary_cluster_size),
                prefix * "boundary_gap_after_published" => repr(Float64(sector.target_window.boundary_gap_after_published)),
                prefix * "boundary_energy_cluster_tol" => repr(Float64(sector.target_window.boundary_energy_cluster_tol)),
                prefix * "guards_after_boundary_cluster" => string(sector.target_window.guards_after_boundary_cluster),
                prefix * "boundary_verified" => string(sector.target_window.boundary_verified),
                prefix * "oversample_tail_completeness" => sector.target_window.oversample_tail_completeness,
                prefix * "oversample_tail_observed_cluster_start" => string(sector.target_window.oversample_tail_observed_cluster_start),
                prefix * "oversample_tail_observed_cluster_size" => string(sector.target_window.oversample_tail_observed_cluster_size),
                prefix * "max_h_residual" => repr(Float64(sector.diagnostics.max_h_residual)),
                prefix * "max_l2_residual" => repr(Float64(sector.max_l2_residual)),
                prefix * "max_c2_residual" => repr(Float64(sector.max_c2_residual)),
                prefix * "post_max_h_residual" => repr(Float64(sector.post_max_h_residual)),
                prefix * "post_max_l2_residual" => repr(Float64(sector.post_max_l2_residual)),
                prefix * "post_max_c2_residual" => repr(Float64(sector.post_max_c2_residual)),
                prefix * "norm_max_abs_deviation" => repr(Float64(sector.norm_max_abs_deviation)),
                prefix * "gram_max_abs_deviation" => repr(Float64(sector.gram_max_abs_deviation)),
                prefix * "post_full_norm_max_abs_deviation" => repr(Float64(sector.post_full_norm_max_abs_deviation)),
                prefix * "pre_full_gram_max_abs_deviation" => repr(Float64(sector.pre_full_gram_max_abs_deviation)),
                prefix * "pre_full_gram_frobenius_defect" => repr(Float64(sector.pre_full_gram_frobenius_defect)),
                prefix * "post_full_gram_max_abs_deviation" => repr(Float64(sector.post_full_gram_max_abs_deviation)),
                prefix * "post_full_gram_frobenius_defect" => repr(Float64(sector.post_full_gram_frobenius_defect)),
            ])
        end
        atomic_write(manifest_path) do io
            write_manifest(io, records)
        end
        manifest_sha = sha256_file(manifest_path)
        atomic_write(joinpath(stage, "manifest.tsv.sha256")) do io
            println(io, manifest_sha, "  manifest.tsv")
        end

        ispath(outdir) && error("Output path appeared while export was running: $outdir")
        mv(stage, outdir)
        println("Published legacy N=8 q11 baseline: $outdir")
        println("CSV SHA256: $csv_sha")
        println("Vector payload SHA256: $payload_sha")
        println("Joint-refinement evidence SHA256: $evidence_sha")
        println("Manifest SHA256: $manifest_sha")
    catch
        println(stderr, "Export was not published. Staging files retained at: $stage")
        rethrow()
    end
end

function run_loaded_export(options, hashes, allocation)
    actual_fuzzified_version = Base.pkgversion(LegacyDQCP.FuzzifiED)
    actual_fuzzified_version == v"1.3.0" || error(
        "Expected FuzzifiED 1.3.0 from legacy Manifest; got $actual_fuzzified_version",
    )
    LegacyDQCP.FuzzifiED.ElementType = Float64
    LegacyDQCP.FuzzifiED.NumThreads = allocation.num_th

    spec = LegacyDQCP.dqcp_model_spec(
        MODEL_PARAMETERS.nm,
        MODEL_PARAMETERS.u0,
        MODEL_PARAMETERS.v0,
    )
    LegacyDQCP.assert_dqcp_model(spec) || error("Legacy model assertion failed")
    complete_workspace = LegacyDQCP.build_workspace(spec)
    # Keep the frozen Hamiltonian/observable terms and (1,1) orbital basis,
    # but release the helper's four prebuilt named sectors. The sidecar below
    # constructs every sector from the separately frozen eight-character map.
    workspace = (
        cfs11=complete_workspace.cfs11,
        qnf11=complete_workspace.qnf11,
        h_terms=complete_workspace.h_terms,
        l2_terms=complete_workspace.l2_terms,
        c2_terms=complete_workspace.c2_terms,
    )
    complete_workspace = nothing
    GC.gc()
    sectors = collect_sectors(workspace, allocation.num_th)
    publish_output(options.outdir, options.root, spec, sectors, hashes, allocation)
    return 0
end

function run_export(args)
    options = parse_args(args)
    validate_output_location(options.outdir, options.root)
    hashes = verify_inputs(options.root)
    allocation = verify_cluster_allocation()

    LinearAlgebra.BLAS.set_num_threads(1)
    LinearAlgebra.BLAS.get_num_threads() == 1 || error("Failed to set BLAS threads to one")
    Base.include(LegacyDQCP, hashes.source_path)
    # The include defines methods inside this private module after run_export
    # was compiled. Enter the full remaining pipeline in the latest world so
    # its direct and nested legacy calls (including collect_sectors) can dispatch
    # to the frozen methods. Wrapping only the first model-spec call would leave
    # later helper calls exposed to the same world-age boundary.
    return Base.invokelatest(run_loaded_export, options, hashes, allocation)
end

function main(args=ARGS)
    try
        return run_export(args)
    catch err
        showerror(stderr, err, catch_backtrace())
        println(stderr)
        return 1
    end
end

end # module LegacyN8Q11Exporter

if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    exit(LegacyN8Q11Exporter.main(ARGS))
end
