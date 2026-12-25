#!/usr/bin/env julia

"""Thin, user-facing O(5) N=4/6/7 spectrum calculator."""

include(joinpath(@__DIR__, "O5Phase1Common.jl"))
using .O5Phase1Common
include(joinpath(@__DIR__, "O5Phase1bBlockLanczos.jl"))
using .O5Phase1bBlockLanczos
using CUDA
using Dates
using FuzzifiED
using KrylovKit
using LinearAlgebra
using Printf
using SparseArrays

const EIG_TOL = 1e-8
const RESIDUAL_TOL = 1e-6
const CPU_RESIDUAL_TOL = 1e-12
const BOUNDARY_TOL = 1e-9
const CUDA_BLOCK_SIZE = 8
const CUDA_MAXITER = 100
const N7_SOLVER_STATES = 128
const N6_SOLVER_STATES = Dict(
    "00p" => 56,
    "00m" => 104,
    "10p" => 56,
    "10m" => 56,
    "20p" => 56,
    "20m" => 56,
    "11m" => 32,
)
const MEMORY_LIMIT_GIB = 7.2
const MEMORY_LIMIT_BYTES = floor(Int, MEMORY_LIMIT_GIB * 2.0^30)
const CPU_DENSE_BACKEND_ID = "julia-linearalgebra-dense-symmetric-fp64-n4-reference-v1"
const SECTOR_TAGS = Tuple(spec.tag for spec in COARSE_SECTORS)

function parse_cli(args)
    values = Dict(
        "N" => "4",
        "sectors" => "all",
        "nev" => "8",
        "backend" => "cuda",
        "output" => "",
        "external_used_bytes" => "",
    )
    aliases = Dict(
        "--N" => "N",
        "--sectors" => "sectors",
        "--nev" => "nev",
        "--backend" => "backend",
        "--output" => "output",
        "--external-used-bytes" => "external_used_bytes",
    )
    iseven(length(args)) || error("arguments must be --name value pairs")
    for i in 1:2:length(args)
        key = get(aliases, args[i], nothing)
        key === nothing && error("unknown argument: $(args[i])")
        values[key] = args[i + 1]
    end

    N = tryparse(Int, values["N"])
    N === nothing && error("--N must be an integer")
    N in (4, 6, 7) || error("quick calculator supports only N in {4,6,7} (received N=$N)")
    nev = tryparse(Int, values["nev"])
    nev === nothing && error("--nev must be an integer")
    nev > 0 || error("--nev must be positive")
    backend = lowercase(values["backend"])
    backend in ("cpu", "cuda") || error("--backend must be cpu or cuda")
    N > 4 && backend != "cuda" && error("N=$N supports only --backend cuda; dense CPU is restricted to N=4")
    selection = lowercase(values["sectors"])
    selection == "all" || selection in SECTOR_TAGS ||
        error("--sectors must be all or one of $(join(SECTOR_TAGS, ", "))")
    N == 7 && selection != "00m" && error("N=7 quick scope is restricted to --sectors 00m")
    N == 7 && nev > N7_SOLVER_STATES &&
        error("N=7 Nev=$nev exceeds the accepted fixed solver request $N7_SOLVER_STATES")
    external_used_bytes = if isempty(values["external_used_bytes"])
        backend == "cuda" && error("CUDA runs require --external-used-bytes from the wrapper preflight")
        0
    else
        parsed = tryparse(Int, values["external_used_bytes"])
        parsed === nothing && error("--external-used-bytes must be an integer")
        parsed >= 0 || error("--external-used-bytes must be nonnegative")
        parsed
    end
    output = isempty(values["output"]) ?
        joinpath(@__DIR__, "..", "results", "quick", Dates.format(Dates.now(Dates.UTC), dateformat"yyyymmddTHHMMSSsssZ")) :
        values["output"]
    specs = selection == "all" ? collect(COARSE_SECTORS) : [only(filter(s -> s.tag == selection, COARSE_SECTORS))]
    route = backend == "cpu" ? "n4-dense-reference" : N == 7 ? "n7-upstream-scalar-cuda" : "block8-cusparse-cuda"
    return (N=N, nev=nev, backend=backend, output=abspath(output), specs=specs,
        external_used_bytes=external_used_bytes, route=route)
end

function request_record(request)
    Dict(
        "N" => request.N,
        "sectors" => [s.tag for s in request.specs],
        "Nev" => request.nev,
        "backend" => request.backend,
        "output" => request.output,
        "solver_route" => request.route,
        "external_gpu_used_bytes" => request.external_used_bytes,
        "gpu_baseline" => request.gpu_baseline,
        "wrapper_gpu_baseline_artifact" => get(ENV, "O5_QUICK_GPU_BASELINE_ARTIFACT", ""),
    )
end

function best_effort(action::Function)
    try
        action()
        return true
    catch
        return false
    end
end

function nvidia_smi_baseline(wrapper_used_bytes::Integer)
    CUDA.functional() || error("CUDA run rejected: CUDA is not functional")
    cuda_device = CUDA.device()
    cuda_uuid = lowercase(replace(string(CUDA.uuid(cuda_device)), "gpu-" => ""))
    executable = Sys.which("nvidia-smi.exe")
    executable === nothing && (executable = Sys.which("nvidia-smi"))
    executable === nothing && error("CUDA run rejected: nvidia-smi is required inside the Julia process")
    command = Cmd([executable, "--query-gpu=index,uuid,memory.total,memory.used",
        "--format=csv,noheader,nounits"])
    lines = filter(!isempty, strip.(split(read(command, String), '\n')))
    matches = filter(lines) do line
        fields = strip.(split(line, ','))
        length(fields) == 4 && replace(lowercase(fields[2]), "gpu-" => "") == cuda_uuid
    end
    length(matches) == 1 || error("CUDA run rejected: nvidia-smi UUID match count $(length(matches)) for active CUDA device")
    fields = strip.(split(only(matches), ','))
    length(fields) == 4 || error("CUDA run rejected: malformed Julia-side nvidia-smi row")
    total_mib = tryparse(Int, fields[3])
    used_mib = tryparse(Int, fields[4])
    total_mib !== nothing && total_mib > 0 || error("CUDA run rejected: invalid total GPU memory")
    used_mib !== nothing && used_mib >= 0 || error("CUDA run rejected: invalid used GPU memory")
    julia_used_bytes = Base.checked_mul(used_mib, 2^20)
    selected_used_bytes = max(Int(wrapper_used_bytes), julia_used_bytes)
    return Dict(
        "source" => "Julia-side nvidia-smi sample matched to active CUDA UUID; selected=max(wrapper,Julia)",
        "index" => fields[1],
        "uuid" => fields[2],
        "cuda_device_ordinal" => Int(CUDA.deviceid(cuda_device)),
        "cuda_device_name" => string(CUDA.name(cuda_device)),
        "cuda_device_uuid" => string(CUDA.uuid(cuda_device)),
        "total_mib" => total_mib,
        "julia_sample_used_mib" => used_mib,
        "julia_sample_used_bytes" => julia_used_bytes,
        "wrapper_sample_used_bytes" => Int(wrapper_used_bytes),
        "selected_used_bytes" => selected_used_bytes,
        "captured_utc" => utc_now(),
    )
end

function csc_validation(A)
    dim = size(A, 1)
    colptr_shape = length(A.colptr) == dim + 1
    pointer_bounds = colptr_shape && first(A.colptr) == 1 && last(A.colptr) == nnz(A) + 1
    pointer_monotone = colptr_shape && issorted(A.colptr)
    row_bounds = length(A.rowval) == nnz(A) && all(i -> 1 <= i <= dim, A.rowval)
    rows_sorted = pointer_bounds && all(1:dim) do j
        first_index, next_index = A.colptr[j], A.colptr[j + 1]
        first_index == next_index || issorted(view(A.rowval, first_index:(next_index - 1)))
    end
    report = Dict(
        "matrix_type" => string(typeof(A)),
        "value_eltype" => string(eltype(A.nzval)),
        "column_pointer_eltype" => string(eltype(A.colptr)),
        "row_index_eltype" => string(eltype(A.rowval)),
        "sparse_csc_float64_int64" => A isa SparseMatrixCSC{Float64,Int64},
        "column_pointer_shape_valid" => colptr_shape,
        "column_pointer_bounds_valid" => pointer_bounds,
        "column_pointers_monotone" => pointer_monotone,
        "row_indices_in_bounds" => row_bounds,
        "row_indices_sorted_per_column" => rows_sorted,
        "exactly_symmetric" => issymmetric(A),
    )
    report["pass"] = all(report[key] === true for key in (
        "sparse_csc_float64_int64", "column_pointer_shape_valid",
        "column_pointer_bounds_valid", "column_pointers_monotone",
        "row_indices_in_bounds", "row_indices_sorted_per_column", "exactly_symmetric"))
    return report
end

function write_preflight_snapshot(path, request, preflights)
    write_json(path, Dict(
        "status" => all(get(p, "pass", false) for p in preflights) ? "pass" : "failed",
        "generated_utc" => utc_now(),
        "request" => request_record(request),
        "memory_limit_gib" => MEMORY_LIMIT_GIB,
        "memory_limit_bytes" => MEMORY_LIMIT_BYTES,
        "memory_limit_mib" => MEMORY_LIMIT_BYTES / 2.0^20,
        "sectors" => preflights,
    ))
end

function gpu_preflight(A, spec, solver_states, ncv, route, external_used_bytes)
    validation = csc_validation(A)
    vectors = route == "block8-cusparse-cuda" ? ncv + solver_states + 16 : max(2 * solver_states, solver_states + 10)
    estimate = conservative_memory_estimate(A, solver_states; vectors=vectors)
    projected = Base.checked_add(external_used_bytes, estimate["conservative_total_bytes"])
    pass = validation["pass"] && projected <= MEMORY_LIMIT_BYTES
    reasons = String[]
    validation["pass"] || push!(reasons, "CSC structure/type validation failed")
    projected <= MEMORY_LIMIT_BYTES || push!(reasons, "external use plus conservative estimate exceeds 7.2 GiB")
    return Dict(
        "sector" => spec.tag,
        "solver_route" => route,
        "solver_states" => solver_states,
        "effective_ncv" => ncv,
        "estimate_vectors" => vectors,
        "estimate" => estimate,
        "external_gpu_used_bytes" => external_used_bytes,
        "external_gpu_used_mib" => external_used_bytes / 2.0^20,
        "projected_total_bytes" => projected,
        "projected_total_mib" => projected / 2.0^20,
        "memory_limit_bytes" => MEMORY_LIMIT_BYTES,
        "memory_limit_mib" => MEMORY_LIMIT_BYTES / 2.0^20,
        "csc_validation" => validation,
        "pass" => pass,
        "failure_reasons" => reasons,
    )
end

function relative_residuals(A, values, vectors)
    result = Vector{Float64}(undef, length(values))
    for i in eachindex(values)
        v = Vector(view(vectors, :, i))
        hv = A * v
        result[i] = norm(hv - values[i] * v) / max(norm(hv), abs(values[i]), 1.0)
    end
    return result
end

function solve_sector(request, spec, preflights, preflight_path)
    N, nev, backend = request.N, request.nev, request.backend
    build_start = time_ns()
    model = build_o5_sector(N, spec; observables=false)
    A = SparseMatrixCSC(model.hmat)
    dim = Int(model.basis.dim)
    size(A) == (dim, dim) || error("sector $(spec.tag): Hamiltonian/basis dimension mismatch")
    all(isfinite, A.nzval) || error("sector $(spec.tag): Hamiltonian contains nonfinite entries")
    safe_limit = backend == "cuda" ? dim - 2 : dim
    nev <= safe_limit || error("sector $(spec.tag): Nev=$nev exceeds safe limit $safe_limit for backend $backend")
    build_seconds = (time_ns() - build_start) / 1e9

    solver_states = backend == "cpu" ? dim :
        N == 7 ? N7_SOLVER_STATES :
        N == 6 ? min(dim - 2, N6_SOLVER_STATES[spec.tag]) :
        min(dim - 2, nev + 4)
    ncv = backend == "cuda" ? effective_ncv(0, solver_states, dim) : nothing
    memory_preflight = nothing
    if backend == "cuda"
        memory_preflight = gpu_preflight(A, spec, solver_states, ncv, request.route, request.external_used_bytes)
        push!(preflights, memory_preflight)
        write_preflight_snapshot(preflight_path, request, preflights)
        @printf("  preflight: dim=%d nnz=%d estimate=%.1f MiB external=%.1f MiB projected=%.1f/%.1f MiB pass=%s\n",
            dim, nnz(A), memory_preflight["estimate"]["conservative_total_bytes"] / 2.0^20,
            memory_preflight["external_gpu_used_mib"], memory_preflight["projected_total_mib"],
            memory_preflight["memory_limit_mib"], string(memory_preflight["pass"]))
        memory_preflight["pass"] || error("sector $(spec.tag): fail-closed CUDA preflight rejected run: $(join(memory_preflight["failure_reasons"], "; "))")
    else
        validation = csc_validation(A)
        validation["pass"] || error("sector $(spec.tag): CPU matrix CSC validation failed")
    end

    solver_report = Dict{String,Any}()
    solve_start = time_ns()
    if request.route == "block8-cusparse-cuda"
        CUDA.functional() || error("CUDA backend requested, but CUDA is not functional")
        dim > CUDA_BLOCK_SIZE || error("sector $(spec.tag): dimension $dim is too small for CUDA block size $CUDA_BLOCK_SIZE")
        initial_block, initialization_report = block_initialization(
            dim, CUDA_BLOCK_SIZE, :analytic;
            seed=0x0a510004,
        )
        solved = solve_blocklanczos(
            A, initial_block;
            device=true,
            solve_states=solver_states,
            krylovdim=ncv,
            maxiter=CUDA_MAXITER,
            tol=EIG_TOL,
        )
        values = solved.values
        vectors = solved.vectors
        solver_report = Dict(
            "algorithm" => "KrylovKit.BlockLanczos",
            "block_size" => CUDA_BLOCK_SIZE,
            "max_iterations" => CUDA_MAXITER,
            "initialization" => initialization_report,
            "convergence_info" => solved.report["convergence_info"],
            "raw_max_h_residual" => solved.report["raw_max_h_residual"],
            "raw_gram_operator_norm" => solved.report["raw_gram_operator_norm"],
        )
    elseif request.route == "n7-upstream-scalar-cuda"
        CUDA.functional() || error("CUDA backend requested, but CUDA is not functional")
        extension = Base.get_extension(FuzzifiED, :FuzzifiEDCUDAExt)
        extension === nothing && error("FuzzifiED CUDA extension is unavailable")
        init = explicit_initvec(dim)
        gpu_init = CUDA.CuArray(init)
        vals, states = FuzzifiED.GetEigensystemCuda(
            model.hmat, solver_states;
            tol=EIG_TOL,
            ncv=ncv,
            initvec=gpu_init,
            disp_std=false,
        )
        CUDA.synchronize()
        raw_values = collect(vals)
        max_eigenvalue_imaginary = maximum(abs, imag.(raw_values))
        max_eigenvalue_imaginary <= 1e-10 ||
            error("N=7 upstream CUDA returned materially complex eigenvalues: max imaginary=$max_eigenvalue_imaginary")
        values = Float64.(real.(raw_values))
        vectors = Matrix(Array(states))
        solver_report = Dict(
            "algorithm" => "FuzzifiED.GetEigensystemCuda (upstream scalar KrylovKit route)",
            "block_size" => nothing,
            "max_iterations" => nothing,
            "initialization" => "deterministic analytic explicit_initvec transferred after preflight",
            "requested_solver_states" => solver_states,
            "returned_vector_eltype" => string(eltype(vectors)),
            "max_eigenvalue_imaginary" => max_eigenvalue_imaginary,
            "convergence_metadata" => "upstream wrapper does not return iteration metadata; published residual gate is authoritative",
        )
    else
        issymmetric(A) || error("sector $(spec.tag): dense CPU reference requires an exactly symmetric Hamiltonian")
        dense = eigen(Symmetric(Matrix(A)))
        values, vectors = Vector{Float64}(dense.values), Matrix{Float64}(dense.vectors)
        solver_report = Dict(
            "algorithm" => "LinearAlgebra.eigen(Symmetric(Matrix(H)))",
            "block_size" => nothing,
            "initialization" => "not applicable",
            "matrix_materialization" => "full dense Float64",
            "full_spectrum_states" => length(values),
        )
    end
    solve_seconds = (time_ns() - solve_start) / 1e9

    finite_eigensystem!(values, vectors)
    length(values) >= nev ||
        error("sector $(spec.tag): solver returned $(length(values)) states, fewer than requested Nev=$nev")
    order = sortperm(values)
    values = values[order]
    vectors = vectors[:, order]
    issorted(values) || error("sector $(spec.tag): eigenvalues are not ascending")
    residuals = relative_residuals(A, values, vectors)
    all(isfinite, residuals) || error("sector $(spec.tag): nonfinite residual")

    published_values = values[1:nev]
    published_residuals = residuals[1:nev]
    max_residual = maximum(published_residuals)
    residual_tol = backend == "cuda" ? RESIDUAL_TOL : CPU_RESIDUAL_TOL
    converged = max_residual <= residual_tol
    converged || error("sector $(spec.tag): maximum relative residual $max_residual exceeds $residual_tol")
    boundary_gap = length(values) > nev ? values[nev + 1] - values[nev] : nothing
    boundary_continues = boundary_gap === nothing ? nothing : abs(boundary_gap) <= BOUNDARY_TOL

    row = Dict(
        "sector" => spec.tag,
        "dimension" => dim,
        "hamiltonian_nnz" => nnz(A),
        "requested_states" => nev,
        "solver_states" => solver_states,
        "returned_states" => length(values),
        "solver_request_fully_returned" => length(values) >= solver_states,
        "published_states" => length(published_values),
        "effective_ncv" => ncv,
        "solver_route" => request.route,
        "eig_tol" => backend == "cuda" ? EIG_TOL : nothing,
        "residual_convergence_tolerance" => residual_tol,
        "converged" => converged,
        "max_relative_residual" => max_residual,
        "minimum_energy" => first(published_values),
        "maximum_energy" => last(published_values),
        "cutoff_gap_to_oversolve_tail" => boundary_gap,
        "cutoff_cluster_continues" => boundary_continues,
        "build_seconds" => build_seconds,
        "solve_seconds" => solve_seconds,
        "total_seconds" => build_seconds + solve_seconds,
        "fallback_used" => false,
        "memory_preflight" => memory_preflight,
        "solver_report" => solver_report,
    )
    return row, published_values, published_residuals
end

function write_spectrum_csv(path, request, results)
    open(path, "w") do io
        println(io, "N,sector,state,energy,relative_residual,converged,backend,solver_route,dimension,hamiltonian_nnz,build_seconds,solve_seconds,cutoff_cluster_continues,memory_preflight_pass,fallback_used")
        for (row, values, residuals) in results
            for state in eachindex(values)
                cutoff = row["cutoff_cluster_continues"] === nothing ? "" : string(row["cutoff_cluster_continues"])
                memory_pass = row["memory_preflight"] === nothing ? "" : string(row["memory_preflight"]["pass"])
                @printf(io, "%d,%s,%d,%.17g,%.17g,%s,%s,%s,%d,%d,%.9f,%.9f,%s,%s,false\n",
                    request.N, row["sector"], state, values[state], residuals[state],
                    string(row["converged"]), request.backend, row["solver_route"],
                    row["dimension"], row["hamiltonian_nnz"], row["build_seconds"],
                    row["solve_seconds"], cutoff, memory_pass)
            end
        end
    end
    return path
end

function solver_summary(request)
    if request.route == "block8-cusparse-cuda"
        return Dict(
            "backend_id" => phase1b_backend_id,
            "algorithm" => "KrylovKit.BlockLanczos over CUDA.CUSPARSE",
            "block_size" => CUDA_BLOCK_SIZE,
            "max_iterations" => CUDA_MAXITER,
            "eig_tol" => EIG_TOL,
            "residual_convergence_tolerance" => RESIDUAL_TOL,
            "published_convergence_basis" => "all published relative residuals <= residual_convergence_tolerance",
            "initialization" => "deterministic analytic block, canonical QR",
            "oversolve_rule" => request.N == 6 ?
                "accepted per-sector N=6 solve-state schedule: 00m=104, 11m=32, all others=56" :
                "min(dimension-2, Nev+4)",
            "ncv_rule" => "min(dimension, max(2*solver_states, solver_states+10))",
            "fallback_used" => false,
        )
    elseif request.route == "n7-upstream-scalar-cuda"
        return Dict(
            "backend_id" => gpu_backend_id,
            "algorithm" => "FuzzifiED.GetEigensystemCuda upstream scalar KrylovKit route",
            "block_size" => nothing,
            "max_iterations" => nothing,
            "eig_tol" => EIG_TOL,
            "residual_convergence_tolerance" => RESIDUAL_TOL,
            "published_convergence_basis" => "all published relative residuals <= residual_convergence_tolerance",
            "initialization" => "deterministic analytic explicit_initvec",
            "oversolve_rule" => "fixed accepted N=7 solver request of 128 states",
            "ncv_rule" => "min(dimension, max(2*128, 128+10)) = 256",
            "scope" => "N=7 00m only; no claim for other N=7 sectors",
            "fallback_used" => false,
        )
    end
    return Dict(
        "backend_id" => CPU_DENSE_BACKEND_ID,
        "algorithm" => "LinearAlgebra.eigen(Symmetric(Matrix(H)))",
        "block_size" => nothing,
        "max_iterations" => nothing,
        "eig_tol" => nothing,
        "residual_convergence_tolerance" => CPU_RESIDUAL_TOL,
        "published_convergence_basis" => "all published relative residuals <= residual_convergence_tolerance",
        "initialization" => "not applicable",
        "oversolve_rule" => "full dense spectrum",
        "ncv_rule" => "not applicable",
        "fallback_used" => false,
    )
end

function main(args=ARGS)
    request = parse_cli(args)
    request = merge(request, (gpu_baseline=nothing,))
    wrapper_baseline = get(ENV, "O5_QUICK_GPU_BASELINE_ARTIFACT", "")
    wrapper_output = get(ENV, "O5_QUICK_WRAPPER_OUTPUT_DIR", "")
    wrapper_entry = !isempty(wrapper_output) && abspath(wrapper_output) == request.output
    !isempty(wrapper_output) && !wrapper_entry &&
        error("wrapper output directory must exactly match the requested output directory")
    wrapper_entry && !ispath(request.output) &&
        error("wrapper output directory must already exist")
    !isempty(wrapper_baseline) && !wrapper_entry &&
        error("wrapper baseline metadata requires an exact wrapper output-directory binding")
    wrapper_entry && request.backend == "cuda" && isempty(wrapper_baseline) &&
        error("CUDA wrapper entry requires an output-local gpu_baseline.json artifact")
    wrapper_entry && request.backend == "cpu" && !isempty(wrapper_baseline) &&
        error("CPU wrapper entry must not provide GPU baseline metadata")
    !isempty(wrapper_baseline) && abspath(wrapper_baseline) != joinpath(request.output, "gpu_baseline.json") &&
        error("wrapper baseline artifact must be the output-local gpu_baseline.json")
    allowed_entries = wrapper_entry ? ["run.stdout.log", "run.stderr.log"] : String[]
    !isempty(wrapper_baseline) && push!(allowed_entries, basename(wrapper_baseline))
    if ispath(request.output)
        isdir(request.output) || error("output exists and is not a directory: $(request.output)")
        entries = sort(readdir(request.output))
        entries == sort(allowed_entries) ||
            error("output directory must be empty except for the current wrapper baseline artifact: $(request.output)")
    else
        mkpath(request.output)
    end
    total_start = time_ns()
    results = Any[]
    preflights = Any[]
    preflight_path = joinpath(request.output, "preflight.json")
    try
        gpu_baseline = request.backend == "cuda" ? nvidia_smi_baseline(request.external_used_bytes) : nothing
        selected_used_bytes = gpu_baseline === nothing ? 0 : gpu_baseline["selected_used_bytes"]
        request = merge(request, (external_used_bytes=selected_used_bytes, gpu_baseline=gpu_baseline))
        request.backend == "cuda" && CUDA.allowscalar(false)
        for spec in request.specs
            println("Building and solving N=$(request.N) sector $(spec.tag) via $(request.route)...")
            row, values, residuals = solve_sector(request, spec, preflights, preflight_path)
            push!(results, (row, values, residuals))
            @printf("  dim=%d, states=%d/%d, solve=%.3f s, max residual=%.3e\n",
                row["dimension"], row["published_states"], row["returned_states"],
                row["solve_seconds"], row["max_relative_residual"])
            if row["cutoff_cluster_continues"] === true
                @printf(stderr,
                    "WARNING: sector %s: Nev=%d cuts a degenerate cluster at E=%.17g; publishing exactly %d rows and recording cutoff_cluster_continues=true.\n",
                    row["sector"], request.nev, row["maximum_energy"], request.nev)
            end
            request.backend == "cuda" && (GC.gc(); CUDA.reclaim(); CUDA.synchronize())
        end
        total_seconds = (time_ns() - total_start) / 1e9
        spectrum_path = joinpath(request.output, "spectrum.csv")
        summary_path = joinpath(request.output, "summary.json")
        write_spectrum_csv(spectrum_path, request, results)
        sector_rows = [x[1] for x in results]
        summary = Dict(
            "status" => "success",
            "mode" => "quick",
            "model" => "O(5) fuzzy-sphere",
            "generated_utc" => utc_now(),
            "request" => request_record(request),
            "solver" => solver_summary(request),
            "memory_preflight" => request.backend == "cuda" ? Dict(
                "artifact" => preflight_path,
                "all_passed" => all(p["pass"] for p in preflights),
                "memory_limit_bytes" => MEMORY_LIMIT_BYTES,
                "memory_limit_mib" => MEMORY_LIMIT_BYTES / 2.0^20,
                "external_gpu_used_bytes" => request.external_used_bytes,
                "sectors" => preflights,
            ) : Dict("required" => false, "reason" => "CPU dense N=4 reference"),
            "all_converged" => all(row["converged"] for row in sector_rows),
            "max_relative_residual" => maximum(row["max_relative_residual"] for row in sector_rows),
            "total_runtime_seconds" => total_seconds,
            "files" => Dict("spectrum_csv" => spectrum_path, "summary_json" => summary_path),
            "sectors" => sector_rows,
        )
        write_json(summary_path, summary)
        println("Spectrum written to $spectrum_path")
        println("Summary written to $summary_path")
        @printf("Completed %d sector(s) in %.3f s; max relative residual %.3e; fallback_used=false\n",
            length(results), total_seconds, summary["max_relative_residual"])
    catch err
        failure_path = joinpath(request.output, "failure.json")
        error_text = sprint(showerror, err, catch_backtrace())
        failure_written = best_effort() do
            write_json(failure_path, Dict(
                "status" => "failed",
                "generated_utc" => utc_now(),
                "request" => request_record(request),
                "error" => error_text,
                "memory_preflight" => preflights,
                "completed_sectors" => [x[1]["sector"] for x in results],
                "fallback_used" => false,
            ))
        end
        best_effort() do
            !failure_written && println(stderr, "FAILURE RECEIPT WRITE ALSO FAILED")
            @printf(stderr, "FAILURE: %s\n", sprint(showerror, err))
            failure_written && @printf(stderr, "Failure artifact: %s\n", failure_path)
        end
        rethrow()
    end
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && main()
