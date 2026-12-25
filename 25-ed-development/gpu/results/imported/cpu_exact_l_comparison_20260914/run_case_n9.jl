#!/usr/bin/env julia

using Dates
using FuzzifiED
using KrylovKit
using LinearAlgebra
using Printf
using SHA
using SparseArrays

const SECTOR = "00p"
const TARGET_ELL = 0
const SOLVE_STATES = 16
const PUBLISHED_STATES = 8
const NCV = 80
const EIG_TOL = 1.0e-8
const PENALTY = 1.0
const RESIDUAL_TOL = 1.0e-6

seconds_since(t0) = (time_ns() - t0) / 1.0e9

function parse_args(args)
    iseven(length(args)) || error("arguments must be --key value pairs")
    parsed = Dict{String,String}()
    for i in 1:2:length(args)
        startswith(args[i], "--") || error("expected --key, got $(args[i])")
        parsed[args[i][3:end]] = args[i + 1]
    end
    for key in ("method", "N", "repeat", "output", "source-root", "paper-root", "harness-root")
        haskey(parsed, key) || error("missing --$key")
    end
    parsed["method"] in ("old", "new") || error("--method must be old or new")
    parse(Int, parsed["N"]) in (6, 9) || error("--N must be 9 (or 6 for the old-path adapter smoke test)")
    parse(Int, parsed["repeat"]) in (1, 2) || error("--repeat must be 1 or 2")
    return parsed
end

file_sha256(path::AbstractString) = open(io -> bytes2hex(sha256(io)), path, "r")

function vector_sha256(values::Vector{Float64})
    return bytes2hex(sha256(reinterpret(UInt8, values)))
end

function explicit_initial_vector(dim::Int)
    # This is the deterministic start-vector recipe used by the audited
    # native exact-L GPU implementation.  Old and new CPU paths use the same
    # rule; their byte hashes differ only because their basis dimensions do.
    vector = collect(range(1.0, 2.0; length=dim))
    vector ./= norm(vector)
    all(isfinite, vector) || error("nonfinite deterministic initial vector")
    return vector
end

function rayleigh_ritz(operator, values::Vector{Float64}, vectors::Matrix{Float64})
    order = sortperm(values)
    input_values = values[order]
    input_vectors = vectors[:, order]
    decomposition = svd(input_vectors; full=false)
    rank_tolerance = max(size(input_vectors)...) * eps(Float64) * maximum(decomposition.S)
    minimum(decomposition.S) > rank_tolerance || error("returned eigenspace is rank deficient")
    q = decomposition.U
    acted = hcat((operator * Vector(view(q, :, j)) for j in axes(q, 2))...)
    projected = q' * acted
    refined = eigen(Symmetric((projected + projected') / 2))
    states = q * refined.vectors
    gram_defect = opnorm(states' * states - I, 2)
    gram_defect <= 1.0e-10 || error("Rayleigh--Ritz orthogonality failed: $gram_defect")
    report = Dict{String,Any}(
        "method" => "thin SVD plus full returned-subspace Rayleigh--Ritz",
        "minimum_input_singular_value" => minimum(decomposition.S),
        "rank_tolerance" => rank_tolerance,
        "gram_operator_norm" => gram_defect,
        "maximum_sorted_eigenvalue_correction" => maximum(abs.(sort(input_values) .- refined.values)),
    )
    return Vector{Float64}(refined.values), Matrix{Float64}(states), report
end

function relative_residual(operator, value::Float64, state::AbstractVector{Float64})
    acted = operator * Vector(state)
    return norm(acted - value * state) / max(norm(acted), abs(value), 1.0)
end

function certified_low_energy_prefix(operator, values::Vector{Float64},
    vectors::Matrix{Float64}; minimum_states::Int, tolerance::Float64)
    residuals = [relative_residual(operator, values[i], view(vectors, :, i))
                 for i in eachindex(values)]
    all(isfinite, residuals) || error("nonfinite Ritz residual")
    first_failure = findfirst(>(tolerance), residuals)
    prefix_count = first_failure === nothing ? length(values) : first_failure - 1
    prefix_count >= minimum_states || error(
        "only $prefix_count contiguous low-energy Ritz states pass residual " *
        "tolerance $tolerance; need at least $minimum_states")
    report = Dict{String,Any}(
        "residual_tolerance" => tolerance,
        "raw_returned_states" => length(values),
        "certified_prefix_states" => prefix_count,
        "first_rejected_state" => first_failure,
        "maximum_certified_prefix_residual" => maximum(residuals[1:prefix_count]),
        "maximum_raw_residual" => maximum(residuals),
        "all_raw_states_certified" => prefix_count == length(values),
    )
    return values[1:prefix_count], vectors[:, 1:prefix_count], report
end

function source_hashes(source_root::String, paper_root::String, harness_root::String)
    paths = Dict(
        "O5NativeExactLFullCPU.jl" => joinpath(source_root, "scripts", "O5NativeExactLFullCPU.jl"),
        "O5NativeExactLRecoupled.jl" => joinpath(source_root, "scripts", "O5NativeExactLRecoupled.jl"),
        "OldMSchemeExactLOracle.jl" => joinpath(source_root, "scripts", "OldMSchemeExactLOracle.jl"),
        "O5Phase1Common.jl" => joinpath(source_root, "scripts", "O5Phase1Common.jl"),
        "SafeFuzzifiedCPU.jl" => joinpath(source_root, "scripts", "SafeFuzzifiedCPU.jl"),
        "source_Project.toml" => joinpath(source_root, "Project.toml"),
        "source_Manifest.toml" => joinpath(source_root, "Manifest.toml"),
        "paper_Project.toml" => joinpath(paper_root, "Project.toml"),
        "paper_entrypoint.jl" => joinpath(paper_root, "src", "FuzzySphereLDiag.jl"),
        "run_case_n9.jl" => joinpath(harness_root, "run_case_n9.jl"),
        "run_n9.ps1" => joinpath(harness_root, "run_n9.ps1"),
    )
    for (label, path) in paths
        isfile(path) || error("provenance source is missing: $label at $path")
    end
    return Dict(label => Dict("path" => abspath(path), "sha256" => file_sha256(path))
                for (label, path) in paths)
end

function _mat_one(nf::Int, i::Int, j::Int)
    result = zeros(Float64, nf, nf)
    result[i, j] = 1.0
    return result
end

"""Build only the old M-scheme penalty OpMat.

The N=6--8 harness expanded H and L2 to full Julia CSC matrices.  At N=9
that creates avoidable copies.  This algebraically identical path constructs
the same basis and terms but materializes only the symmetric lower-triangle
FuzzifiED OpMat for H+L2.  L2 itself is materialized later in postprocessing
to certify the physical H=A-L2 states.
"""
function build_old(N::Int, common)
    spec = only(filter(item -> item.tag == SECTOR, common.COARSE_SECTORS))
    nf, no, ne = 6, 6N, N
    FuzzifiED.ObsNormRadSq = N
    qnd = [
        GetNeQNDiag(no), GetLz2QNDiag(N, nf),
        GetFlavQNDiag(N, nf, Dict(1 => 1, 2 => -1)),
        GetFlavQNDiag(N, nf, Dict(3 => 1, 4 => -1), 2),
        GetFlavQNDiag(N, nf, Dict(f => 1 for f in 1:5), 0, 2),
    ]
    ryqn = GetRotyQNOffd(N, nf)
    confs = Confs(no, [ne, 0, spec.q1, spec.q2, spec.parity], qnd)
    basis = Basis(confs, [spec.ry], [ryqn])

    matu = Matrix{ComplexF64}(I, nf, nf)
    for i in (1, 3)
        matu[i:i+1, i:i+1] =
            [1 / sqrt(2) 1 / sqrt(2); im / sqrt(2) -im / sqrt(2)]
    end
    mat0 = _mat_one(nf, nf, nf)
    matv = [matu' * (_mat_one(nf, i, nf) + _mat_one(nf, nf, i)) * matu
            for i in 1:5]
    obsne = GetDensityObs(N, nf)
    obsv = GetDensityObs.(N, nf, matv)
    density = GetIntegral(obsne' * obsne)
    gradient = GetIntegral(obsv' * Laplacian.(obsv))
    field = GetPolTerms(N, nf, mat0)
    hterms = SimplifyTerms(density - 0.197 * gradient - 0.0985 * field)
    l2terms = GetL2Terms(N, nf)
    penalty_terms = SimplifyTerms(hterms + PENALTY * l2terms)
    solver = OpMat(Operator(basis, penalty_terms); disp_std=false)
    return (solver=solver, physical=nothing, hterms=hterms, l2=nothing,
        l2terms=l2terms, basis=basis, dimension=Int(basis.dim),
        metadata=Dict{String,Any}(
            "path" => "memory-bounded full M-scheme H+L2 symmetric OpMat",
            "penalty" => PENALTY,
            "native_exact_l_basis" => false,
            "full_mscheme_constructed" => true,
            "configuration_count" => Int(confs.ncf),
            "solver_lower_triangle_entries" => Int(solver.nel),
            "storage" => "FuzzifiED symmetric lower triangle; no full CSC expansion",
        ))
end

function build_new(N::Int, recoupled)
    built = Base.invokelatest(recoupled.build_native_exact_l_recoupled, N;
        sector=SECTOR, ell=TARGET_ELL, clear_caches=true, full_only=true)
    solver = SparseMatrixCSC{Float64,Int64}(built.full)
    return (solver=solver, physical=solver, hterms=nothing, l2=nothing, l2terms=nothing,
        basis=nothing, dimension=Int(built.dimension),
        metadata=Dict{String,Any}(
            "path" => "paper-native six-tower exact-L recursive-9j full Hamiltonian",
            "native_exact_l_basis" => true,
            "full_mscheme_constructed" => false,
            "solver_stored_entries" => nnz(solver),
            "physical_h_nnz" => nnz(built.full),
            "assembly_timings_seconds" => built.timings,
            "projection_maximum_residual" => built.projection_report["maximum_residual"],
            "assembly_hermiticity_defect" => built.projection_report[
                "assembly_hermiticity_defects"]["full"],
        ))
end

function state_records_new(built, solver_values, states)
    records = Dict{String,Any}[]
    for i in eachindex(solver_values)
        state = Vector{Float64}(view(states, :, i))
        state ./= norm(state)
        solver_value = Float64(solver_values[i])
        solver_state = built.solver * state
        solver_residual = norm(solver_state - solver_value * state) /
            max(norm(solver_state), abs(solver_value), 1.0)
        hstate = built.physical * state
        energy = Float64(real(dot(state, hstate)))
        h_residual = norm(hstate - energy * state) / max(norm(hstate), abs(energy), 1.0)
        l2 = 0.0
        l2_residual = 0.0
        ell = TARGET_ELL
        is_target = true
        all(isfinite, (solver_value, solver_residual, energy, h_residual, l2, l2_residual)) ||
            error("nonfinite state record")
        push!(records, Dict{String,Any}(
            "solver_state" => i,
            "solver_value" => solver_value,
            "solver_relative_residual" => solver_residual,
            "energy" => energy,
            "physical_h_relative_residual" => h_residual,
            "l2" => l2,
            "l2_relative_residual" => l2_residual,
            "ell" => ell,
            "is_target" => is_target,
        ))
    end
    sort!(records; by=record -> (record["energy"], record["ell"]))
    return records
end

function state_records_old_sequential(basis, hterms, l2terms, solver_values,
    states, solver_residuals)
    hmat = OpMat(Operator(basis, hterms); disp_std=false)
    energies = Float64[]
    h_residuals = Float64[]
    for i in eachindex(solver_values)
        state = Vector{Float64}(view(states, :, i))
        hstate = hmat * state
        energy = Float64(real(dot(state, hstate)))
        push!(energies, energy)
        push!(h_residuals,
            norm(hstate - energy * state) / max(norm(hstate), abs(energy), 1.0))
    end
    h_entries = Int(hmat.nel)
    hmat = nothing
    GC.gc(true)

    l2mat = OpMat(Operator(basis, l2terms); disp_std=false)
    records = Dict{String,Any}[]
    for i in eachindex(solver_values)
        state = Vector{Float64}(view(states, :, i))
        lstate = l2mat * state
        l2 = Float64(real(dot(state, lstate)))
        l2_residual = norm(lstate - l2 * state) /
            max(norm(lstate), abs(l2), 1.0)
        ell = round(Int, (-1 + sqrt(max(0.0, 1 + 4l2))) / 2)
        is_target = ell == TARGET_ELL &&
            abs(l2 - TARGET_ELL * (TARGET_ELL + 1)) <= 1.0e-6 &&
            l2_residual <= RESIDUAL_TOL
        all(isfinite, (solver_values[i], solver_residuals[i], energies[i],
            h_residuals[i], l2, l2_residual)) || error("nonfinite state record")
        push!(records, Dict{String,Any}(
            "solver_state" => i,
            "solver_value" => solver_values[i],
            "solver_relative_residual" => solver_residuals[i],
            "energy" => energies[i],
            "physical_h_relative_residual" => h_residuals[i],
            "l2" => l2,
            "l2_relative_residual" => l2_residual,
            "ell" => ell,
            "is_target" => is_target,
        ))
    end
    l2_entries = Int(l2mat.nel)
    sort!(records; by=record -> (record["energy"], record["ell"]))
    return records, Dict{String,Any}(
        "physical_h_lower_triangle_entries" => h_entries,
        "l2_lower_triangle_entries" => l2_entries,
        "post_storage" => "penalty released, then H and L2 materialized sequentially",
    )
end

function write_spectrum(path::String, records)
    ispath(path) && error("refusing to overwrite $path")
    open(path, "w") do io
        println(io, "row,solver_state,solver_value,energy,ell,is_target,solver_relative_residual,physical_h_relative_residual,l2,l2_relative_residual")
        for (row, record) in enumerate(records)
            @printf(io, "%d,%d,%.17g,%.17g,%d,%s,%.17g,%.17g,%.17g,%.17g\n",
                row, record["solver_state"], record["solver_value"], record["energy"],
                record["ell"], string(record["is_target"]),
                record["solver_relative_residual"], record["physical_h_relative_residual"],
                record["l2"], record["l2_relative_residual"])
        end
    end
end

function main(args=ARGS)
    parsed = parse_args(args)
    method = parsed["method"]
    N = parse(Int, parsed["N"])
    repeat = parse(Int, parsed["repeat"])
    output = abspath(parsed["output"])
    source_root = abspath(parsed["source-root"])
    paper_root = abspath(parsed["paper-root"])
    harness_root = abspath(parsed["harness-root"])
    ispath(output) && error("refusing to overwrite output: $output")
    mkpath(output)

    FuzzifiED.ElementType = Float64
    FuzzifiED.NumThreads = 1
    BLAS.set_num_threads(1)

    include(joinpath(source_root, "scripts", "O5Phase1Common.jl"))
    common = Main.O5Phase1Common
    recoupled = nothing
    if method == "new"
        include(joinpath(source_root, "scripts", "O5NativeExactLRecoupled.jl"))
        recoupled = Main.O5NativeExactLRecoupled
    end

    GC.gc(true)
    prebuild_sys_maxrss_bytes = Sys.maxrss()
    computation_started = time_ns()
    build_started = time_ns()
    built = method == "old" ? build_old(N, common) : build_new(N, recoupled)
    build_seconds = seconds_since(build_started)
    built.dimension > NCV || error("fixed ncv=$NCV requires dimension > $NCV")

    initial = explicit_initial_vector(built.dimension)
    initial_hash = vector_sha256(initial)
    initial_norm = norm(initial)
    algorithm = KrylovKit.Arnoldi(
        krylovdim=min(NCV, built.dimension - 1),
        maxiter=1000,
        tol=EIG_TOL,
        orth=KrylovKit.ModifiedGramSchmidt2(),
        eager=false,
        verbosity=0,
    )
    solve_started = time_ns()
    solver_values, solver_vectors, solver_info = KrylovKit.eigsolve(
        vector -> built.solver * vector,
        initial,
        SOLVE_STATES,
        :SR,
        algorithm,
    )
    solve_seconds = seconds_since(solve_started)
    Int(solver_info.converged) >= SOLVE_STATES || error(
        "Arnoldi converged $(solver_info.converged) states; need $SOLVE_STATES")
    maximum(abs, imag.(solver_values)) <= 1.0e-10 || error(
        "unexpected complex Ritz values for a real-symmetric operator")
    raw_values = Float64.(real.(solver_values))
    raw_vectors = Matrix{Float64}(hcat(
        (Float64.(real.(vector)) for vector in solver_vectors)...))
    all(isfinite, raw_values) && all(isfinite, raw_vectors) ||
        error("nonfinite raw Arnoldi eigensystem")

    post_started = time_ns()
    values, states, refinement = rayleigh_ritz(
        built.solver, Vector{Float64}(raw_values), Matrix{Float64}(raw_vectors))
    values, states, prefix_report = certified_low_energy_prefix(
        built.solver, values, states;
        minimum_states=PUBLISHED_STATES + 1,
        tolerance=RESIDUAL_TOL,
    )
    raw_vectors = nothing
    solver_vectors = nothing
    initial = nothing
    if method == "old"
        solver_residuals = [relative_residual(
            built.solver, values[i], view(states, :, i)) for i in eachindex(values)]
        old_basis, old_hterms, old_l2terms = built.basis, built.hterms, built.l2terms
        built = merge(built, (solver=nothing, physical=nothing, l2=nothing))
        GC.gc(true)
        records, sequential_metadata = state_records_old_sequential(
            old_basis, old_hterms, old_l2terms, values, states, solver_residuals)
        merge!(built.metadata, sequential_metadata)
    else
        records = state_records_new(built, values, states)
    end
    target_records = filter(record -> record["is_target"], records)
    length(target_records) >= PUBLISHED_STATES + 1 || error(
        "only $(length(target_records)) certified target-L states; need " *
        "$(PUBLISHED_STATES + 1) including the cutoff guard state")
    published = target_records[1:PUBLISHED_STATES]
    maximum(record["physical_h_relative_residual"] for record in published) <= RESIDUAL_TOL ||
        error("physical H residual gate failed")
    maximum(record["l2_relative_residual"] for record in published) <= RESIDUAL_TOL ||
        error("L2 residual gate failed")
    post_seconds = seconds_since(post_started)
    total_seconds = seconds_since(computation_started)

    hashes = source_hashes(source_root, paper_root, harness_root)
    report = Dict{String,Any}(
        "schema_version" => "o5-cpu-n9-comparison-case-v1",
        "status" => "computed",
        "generated_utc" => Dates.format(now(UTC), dateformat"yyyy-mm-ddTHH:MM:SS.sssZ"),
        "method" => method,
        "N" => N,
        "repeat" => repeat,
        "sector" => SECTOR,
        "target_ell" => TARGET_ELL,
        "precision" => "Float64",
        "solve_states" => SOLVE_STATES,
        "published_states" => PUBLISHED_STATES,
        "ncv" => NCV,
        "eig_tol" => EIG_TOL,
        "residual_tol" => RESIDUAL_TOL,
        "dimension" => built.dimension,
        "algorithm" => "KrylovKit.Arnoldi CPU sparse matvec, ModifiedGramSchmidt2, eager=false",
        "solver_info" => Dict(
            "converged" => Int(solver_info.converged),
            "numiter" => Int(solver_info.numiter),
            "numops" => Int(solver_info.numops),
            "maxiter" => 1000,
        ),
        "initial_vector" => Dict(
            "semantics" => "v=range(1.0,2.0;length=dimension), then Euclidean normalization in each method coordinate space",
            "sha256_float64_bytes" => initial_hash,
            "norm" => initial_norm,
        ),
        "phase_seconds" => Dict(
            "build" => build_seconds,
            "solve" => solve_seconds,
            "post" => post_seconds,
            "total" => total_seconds,
        ),
        "maximum_residuals" => Dict(
            "solver_returned" => maximum(record["solver_relative_residual"] for record in records),
            "solver_raw_after_refinement" => prefix_report["maximum_raw_residual"],
            "published_physical_h" => maximum(record["physical_h_relative_residual"] for record in published),
            "published_l2" => maximum(record["l2_relative_residual"] for record in published),
        ),
        "target_state_count_in_returned_subspace" => length(target_records),
        "published_energies" => [record["energy"] for record in published],
        "published_cutoff_gap" => target_records[PUBLISHED_STATES + 1]["energy"] -
            target_records[PUBLISHED_STATES]["energy"],
        "rayleigh_ritz" => refinement,
        "certified_low_energy_prefix" => prefix_report,
        "build_metadata" => built.metadata,
        "records" => records,
        "process" => Dict(
            "pid" => getpid(),
            "command" => get(ENV, "O5_CPU_EXACT_COMMAND", "direct invocation"),
            "julia_executable" => joinpath(Sys.BINDIR, Base.julia_exename()),
            "julia_version" => string(VERSION),
            "fuzzified_version" => string(Base.pkgversion(FuzzifiED)),
            "krylovkit_version" => string(Base.pkgversion(KrylovKit)),
            "active_project" => Base.active_project(),
            "julia_threads" => Threads.nthreads(),
            "blas_threads" => BLAS.get_num_threads(),
            "fuzzified_threads" => FuzzifiED.NumThreads,
            "cpu_model" => isempty(Sys.cpu_info()) ? "unavailable" : Sys.cpu_info()[1].model,
            "prebuild_sys_maxrss_bytes" => prebuild_sys_maxrss_bytes,
            "worker_sys_maxrss_bytes" => Sys.maxrss(),
        ),
        "source_hashes" => hashes,
    )

    write_spectrum(joinpath(output, "spectrum.csv"), records)
    Base.invokelatest(common.write_json, joinpath(output, "worker.json"), report)
    max_solver_residual = report["maximum_residuals"]["solver_returned"]
    println("computed method=$method N=$N repeat=$repeat dim=$(built.dimension) " *
            "build=$(round(build_seconds; digits=6)) solve=$(round(solve_seconds; digits=6)) " *
            "post=$(round(post_seconds; digits=6)) maxres=$max_solver_residual")
end

main()
