module ExactLPenaltyPilot

"""Sparse target-L physical oracle for sizes that reject dense L2 projection.

The solver diagonalizes `H + mu*L2` in the existing M=0/Ry m-scheme.  For the
lowest angular momentum compatible with Ry, the positive penalty moves every
higher-L multiplet upward without changing the target-L eigenvectors or their
physical H energies.  This computes and certifies real target-L spectra at
N=7 and N=8, but deliberately does not claim a native coupled basis or reduced GPU
operator storage.
"""

using CUDA
using Dates
using FuzzifiED
using KrylovKit
using LinearAlgebra
using Printf
using SparseArrays

include(joinpath(@__DIR__, "O5Phase1Common.jl"))
using .O5Phase1Common
include(joinpath(@__DIR__, "ExactLProjectionPilot.jl"))
using .ExactLProjectionPilot: exact_l_dimension_census

export compute_o5_exact_l_penalty, write_penalty_outputs

const DEFAULT_PENALTY = 1.0
const DEFAULT_SOLVE_STATES = 16
const DEFAULT_NCV = 80
const DEFAULT_MAXITER = 100
const DEFAULT_EIG_TOL = 1e-8
const PUBLISHED_RESIDUAL_TOL = 1e-8
const RETURNED_RESIDUAL_TOL = 1e-6
const LABEL_TOL = 1e-6
const BOUNDARY_TOL = 1e-9
const GPU_MEMORY_LIMIT_BYTES = floor(Int, 7.2 * 2.0^30)
const WORKSPACE_SAFETY_BYTES = 256 * 2^20

"""Avoid CUDA.jl 5.11's Windows `Pipe()` failure when launching ptxas.

The upstream helper captures compiler output through a Julia pipe.  On this
host that pipe inherits an invalid descriptor even when Julia itself is
started with file redirection.  Replacing the generic helper keeps the
upstream compiler invocation and captures the same combined log in a temporary
file.  The generic signature is intentional because CUDA.jl may wrap `Cmd`
values before this helper is called.
"""
function _install_windows_cuda_compiler_capture!()
    Sys.iswindows() || return false
    @eval CUDA begin
        function run_and_collect(cmd)
            path, initial = mktemp()
            close(initial)
            try
                proc = open(path, "w") do stream
                    run(pipeline(ignorestatus(cmd); stdout=stream, stderr=stream), wait=true)
                end
                return proc, strip(read(path, String))
            finally
                rm(path; force=true)
            end
        end
    end
    return true
end

# Install before `compute_o5_exact_l_penalty` is first called.  Defining the
# replacement inside that function leaves already-compiled CUDA call sites in
# the older Julia method world.
const WINDOWS_CUDA_COMPILER_CAPTURE_INSTALLED =
    _install_windows_cuda_compiler_capture!()

function _sector_spec(sector::AbstractString)
    matches = filter(spec -> spec.tag == sector, COARSE_SECTORS)
    length(matches) == 1 || error("unknown sector $sector")
    return only(matches)
end

"""Reset/read CUDA.jl's process-local stream-ordered pool high-water marks.

Unlike device-wide `nvidia-smi` totals on Windows/WDDM, these counters belong
to the Julia process that owns the allocations.  They exclude driver/context
overhead, so reports retain the external device-wide telemetry as a separate
diagnostic rather than conflating the two quantities.
"""
function _cuda_pool_high_water(; reset::Bool=false)
    pool = CUDA.pool_create(CUDA.device())
    if reset
        CUDA.attribute!(pool, CUDA.MEMPOOL_ATTR_USED_MEM_HIGH, UInt64(0))
        CUDA.attribute!(pool, CUDA.MEMPOOL_ATTR_RESERVED_MEM_HIGH, UInt64(0))
    end
    return Dict{String,Any}(
        "used_high_bytes" => Int(CUDA.attribute(UInt64, pool,
            CUDA.MEMPOOL_ATTR_USED_MEM_HIGH)),
        "reserved_high_bytes" => Int(CUDA.attribute(UInt64, pool,
            CUDA.MEMPOOL_ATTR_RESERVED_MEM_HIGH)),
        "used_current_bytes" => Int(CUDA.used_memory()),
        "reserved_current_bytes" => Int(CUDA.cached_memory()),
        "scope" => "CUDA stream-ordered memory pool owned by this Julia process",
        "excludes" => "CUDA driver/context and non-pool library allocations",
    )
end

function _minimal_ell(spec)
    spec.ry == 1 && return 0
    spec.ry == -1 && return 1
    error("sector $(spec.tag) has unsupported Ry=$(spec.ry)")
end

function _ell_from_expectation(value::Real)
    value >= -LABEL_TOL || error("negative L2 expectation outside tolerance: $value")
    ell = round(Int, (-1 + sqrt(max(0.0, 1 + 4 * value))) / 2)
    expected = Float64(ell * (ell + 1))
    abs(value - expected) <= LABEL_TOL * max(1.0, expected) ||
        error("L2 expectation $value is not compatible with integer L(L+1)")
    return ell, expected
end

function _operator_memory_estimate(mat, ncv::Integer)
    dim, entries = mat isa SparseMatrixCSC ?
        (size(mat, 1), nnz(mat)) : (Int(mat.dimd), Int(mat.nel))
    csc_bytes = Base.checked_add(Base.checked_mul(8, dim + 1),
        Base.checked_mul(16, entries))
    krylov_bytes = Base.checked_mul(8, Base.checked_mul(dim, Int(ncv)))
    conservative = Base.checked_add(WORKSPACE_SAFETY_BYTES,
        Base.checked_add(csc_bytes, krylov_bytes))
    return Dict{String,Any}(
        "operator_csc_bytes" => csc_bytes,
        "krylov_vector_bytes" => krylov_bytes,
        "workspace_safety_bytes" => WORKSPACE_SAFETY_BYTES,
        "conservative_incremental_bytes" => conservative,
        "conservative_incremental_mib" => conservative / 2.0^20,
        "memory_limit_bytes" => GPU_MEMORY_LIMIT_BYTES,
        "memory_limit_mib" => GPU_MEMORY_LIMIT_BYTES / 2.0^20,
        "estimate_is_peak_measurement" => false,
    )
end

function _state_records(H::SparseMatrixCSC{Float64,Int64},
    L2::SparseMatrixCSC{Float64,Int64}, penalty_values, vectors,
    penalty::Float64)

    records = Dict{String,Any}[]
    for state in eachindex(penalty_values)
        v = Vector{Float64}(view(vectors, :, state))
        nv = norm(v)
        isfinite(nv) && nv > 0 || error("state $state has invalid norm")
        v ./= nv
        hv, l2v = H * v, L2 * v
        energy = dot(v, hv)
        l2_expectation = dot(v, l2v)
        ell, expected_l2 = _ell_from_expectation(l2_expectation)
        h_residual = norm(hv - energy * v) / max(norm(hv), abs(energy), 1.0)
        l2_residual = norm(l2v - expected_l2 * v) /
            max(norm(l2v), abs(expected_l2), 1.0)
        penalty_identity_error = abs(penalty_values[state] -
            (energy + penalty * expected_l2)) /
            max(abs(penalty_values[state]), abs(energy + penalty * expected_l2), 1.0)
        all(isfinite, (energy, l2_expectation, h_residual, l2_residual,
            penalty_identity_error)) || error("state $state has nonfinite diagnostics")
        l2_residual <= RETURNED_RESIDUAL_TOL ||
            error("state $state is not an exact-L eigenstate: residual=$l2_residual")
        h_residual <= RETURNED_RESIDUAL_TOL ||
            error("state $state is not an H eigenstate: residual=$h_residual")
        penalty_identity_error <= RETURNED_RESIDUAL_TOL ||
            error("state $state violates H+mu*L2 identity: error=$penalty_identity_error")
        push!(records, Dict(
            "penalty_rank" => state,
            "penalty_eigenvalue" => Float64(penalty_values[state]),
            "energy" => energy,
            "ell" => ell,
            "l2_expectation" => l2_expectation,
            "expected_l2" => expected_l2,
            "relative_h_residual" => h_residual,
            "relative_l2_residual" => l2_residual,
            "penalty_identity_relative_error" => penalty_identity_error,
        ))
    end
    return records
end

"""Orthonormalize the returned invariant subspace and redo Rayleigh--Ritz.

Scalar GPU Lanczos can return individually converged vectors whose accumulated
cross-cluster Gram defect is above the strict `1e-10` publication gate.  An SVD
followed by Rayleigh--Ritz changes only the returned subspace, restores a
canonical orthonormal basis, and cannot manufacture convergence: the later
full-space H/L2/C2 residual gates remain authoritative.
"""
function _rayleigh_ritz_subspace(operator, input_values, input_vectors)
    values = Vector{Float64}(input_values)
    vectors = Matrix{Float64}(input_vectors)
    all(isfinite, values) && all(isfinite, vectors) ||
        error("nonfinite eigensystem before Rayleigh--Ritz")
    norms = [norm(view(vectors, :, j)) for j in axes(vectors, 2)]
    all(x -> isfinite(x) && x > 0, norms) ||
        error("zero/nonfinite vector before Rayleigh--Ritz")
    vectors ./= reshape(norms, 1, :)
    input_gram = opnorm(vectors' * vectors - I, 2)

    decomposition = svd(vectors; full=false)
    rank_tolerance = max(size(vectors)...) * eps(Float64) *
        maximum(decomposition.S)
    minimum(decomposition.S) > rank_tolerance ||
        error("rank-deficient returned eigenspace before Rayleigh--Ritz")
    q = decomposition.U
    acted = Matrix{Float64}(undef, size(q))
    for j in axes(q, 2)
        acted[:, j] = operator * Vector(view(q, :, j))
    end
    projected = q' * acted
    ritz = eigen(Symmetric((projected + projected') / 2))
    polished = q * ritz.vectors
    output_gram = opnorm(polished' * polished - I, 2)
    output_gram <= 1e-10 || error(
        "Rayleigh--Ritz orthogonality gate failed: $output_gram")
    report = Dict{String,Any}(
        "method" => "thin SVD plus full returned-subspace Rayleigh--Ritz",
        "input_gram_operator_norm" => input_gram,
        "minimum_input_singular_value" => minimum(decomposition.S),
        "rank_tolerance" => rank_tolerance,
        "output_gram_operator_norm" => output_gram,
        "maximum_sorted_eigenvalue_correction" => maximum(abs.(
            sort(values) - Vector{Float64}(ritz.values))),
    )
    return Vector{Float64}(ritz.values), Matrix{Float64}(polished), report
end

"""Keep the contiguous low-energy Ritz prefix certified in the full space."""
function _certified_low_energy_prefix(operator, values, vectors;
    minimum_states::Integer, tolerance::Real)

    residuals = Float64[]
    for state in eachindex(values)
        v = Vector{Float64}(view(vectors, :, state))
        acted = operator * v
        push!(residuals, norm(acted - values[state] * v) /
            max(norm(acted), abs(values[state]), 1.0))
    end
    all(isfinite, residuals) || error("nonfinite Ritz residual")
    first_failure = findfirst(>(Float64(tolerance)), residuals)
    prefix_count = first_failure === nothing ? length(values) : first_failure - 1
    prefix_count >= minimum_states || error(
        "only $prefix_count contiguous low-energy Ritz states pass residual " *
        "tolerance $tolerance; need at least $minimum_states")
    report = Dict{String,Any}(
        "residual_tolerance" => Float64(tolerance),
        "raw_returned_states" => length(values),
        "certified_prefix_states" => prefix_count,
        "first_rejected_state" => first_failure,
        "maximum_certified_prefix_residual" => maximum(residuals[1:prefix_count]),
        "all_raw_states_certified" => prefix_count == length(values),
    )
    return Vector{Float64}(values[1:prefix_count]),
        Matrix{Float64}(vectors[:, 1:prefix_count]), report
end

"""Compute the lowest physical states at the minimal L allowed by Ry."""
function compute_o5_exact_l_penalty(; N::Integer=7, sector::AbstractString="00p",
    ell::Integer=0, nev::Integer=8, backend::Symbol=:cpu,
    penalty::Real=DEFAULT_PENALTY, solve_states::Integer=DEFAULT_SOLVE_STATES,
    ncv::Integer=DEFAULT_NCV, eig_tol::Real=DEFAULT_EIG_TOL,
    run_census::Bool=false)

    compute_started = time_ns()
    N >= 3 || error("N must be at least 3")
    6 * N <= 63 || error("O(5) Int64 bitstring encoding requires 6*N <= 63")
    backend in (:cpu, :cuda) || error("backend must be :cpu or :cuda")
    nev > 0 || error("nev must be positive")
    solve_states >= nev + 1 || error("solve_states must include an oversolve tail")
    ncv >= solve_states + 2 || error("ncv must be at least solve_states+2")
    if backend == :cuda && N >= 7 && nev <= 8
        solve_states >= 16 || error(
            "N>=7 CUDA needs solve_states>=16: a 12-state screening run missed a low-energy multiplicity")
        ncv >= 80 || error(
            "N>=7 CUDA needs ncv>=80 for the validated eight-state physical fast path")
    end
    isfinite(penalty) && penalty > 0 || error("penalty must be finite and positive")
    isfinite(eig_tol) && eig_tol > 0 || error("eig_tol must be finite and positive")
    spec = _sector_spec(sector)
    minimal_ell = _minimal_ell(spec)
    ell == minimal_ell || error(
        "linear L2 penalty safely isolates only the minimal L=$minimal_ell in sector $sector")

    census_started = time_ns()
    census = run_census ? exact_l_dimension_census(; N=N, sector=sector, ell=ell) : nothing
    census_seconds = (time_ns() - census_started) / 1e9
    census === nothing || census["target_exact_l_dimension"] > nev ||
        error("target exact-L block is too small for requested states plus tail")

    build_started = time_ns()
    fast_cuda = backend == :cuda
    model = build_o5_sector(N, spec; observables=!fast_cuda)
    if fast_cuda
        # The physical fast path needs H and L2, but not C2.  Reuse the two
        # assembled sparse matrices instead of traversing the basis a third
        # time to construct an equivalent H+mu*L2 OpMat.
        l2mat = OpMat(Operator(model.basis, model.l2terms); disp_std=false)
        H = SparseMatrixCSC(model.hmat)
        L2 = SparseMatrixCSC(l2mat)
        penalty_operator = H + Float64(penalty) * L2
        dropzeros!(penalty_operator)
        penalty_storage = "full symmetric SparseMatrixCSC assembled from H and L2"
    else
        penalty_terms = SimplifyTerms(model.hterms + Float64(penalty) * model.l2terms)
        penalty_operator = OpMat(Operator(model.basis, penalty_terms); disp_std=false)
        H = SparseMatrixCSC(model.hmat)
        L2 = SparseMatrixCSC(model.l2mat)
        penalty_storage = "FuzzifiED symmetric OpMat payload"
    end
    build_seconds = (time_ns() - build_started) / 1e9
    dim = Int(model.basis.dim)
    size(H) == size(L2) == (dim, dim) || error("operator dimensions disagree")
    issymmetric(H) && issymmetric(L2) || error("H and L2 must be exactly symmetric")
    solve_states <= dim - 2 || error("solve_states exceeds safe eigensolver range")
    actual_ncv = effective_ncv(ncv, solve_states, dim)
    memory = _operator_memory_estimate(penalty_operator, actual_ncv)

    gpu = nothing
    gpu_transfer_seconds = 0.0
    device_to_host_seconds = 0.0
    solver_info = nothing
    raw_values, raw_vectors, solve_seconds = if backend == :cpu
        solve_started = time_ns()
        values, vectors = safe_native_get_eigensystem(penalty_operator, solve_states;
            tol=Float64(eig_tol), ncv=actual_ncv,
            initvec=explicit_initvec(dim), disp_std=false)
        (values, vectors, (time_ns() - solve_started) / 1e9)
    else
        CUDA.functional() || error("CUDA backend requested but CUDA is not functional")
        Base.get_extension(FuzzifiED, :FuzzifiEDCUDAExt) === nothing &&
            error("FuzzifiED CUDA extension is unavailable")
        CUDA.allowscalar(false)
        _cuda_pool_high_water(; reset=true)
        available = Int(CUDA.available_memory())
        memory["conservative_incremental_bytes"] <= GPU_MEMORY_LIMIT_BYTES ||
            error("GPU memory estimate exceeds the 7.2 GiB project cap")
        memory["conservative_incremental_bytes"] <= available ||
            error("GPU memory estimate exceeds currently available device memory")

        transfer_started = time_ns()
        penalty_gpu = CUDA.CUSPARSE.CuSparseMatrixCSC(penalty_operator)
        init = CUDA.CuArray(explicit_initvec(dim))
        CUDA.synchronize()
        gpu_transfer_seconds = (time_ns() - transfer_started) / 1e9

        # Keep the matrix resident and call KrylovKit directly.  The upstream
        # wrapper recreates the device CSC every call and hides convergence
        # metadata.  Arnoldi is intentional: scalar Lanczos missed low-energy
        # multiplicities in the N=7 screening calculation.
        algorithm = KrylovKit.Arnoldi(
            krylovdim=actual_ncv, maxiter=DEFAULT_MAXITER,
            tol=Float64(eig_tol), orth=KrylovKit.ModifiedGramSchmidt2(),
            eager=false, verbosity=0)
        solve_started = time_ns()
        values_device, vector_list, info = KrylovKit.eigsolve(
            x -> penalty_gpu * x, init, Int(solve_states), :SR, algorithm)
        CUDA.synchronize()
        eigensolve_seconds = (time_ns() - solve_started) / 1e9

        d2h_started = time_ns()
        host_values = Float64.(real.(values_device))
        host_vectors = Matrix{Float64}(hcat(Array.(vector_list)...))
        device_to_host_seconds = (time_ns() - d2h_started) / 1e9
        normres = Float64.(collect(info.normres))
        solver_info = Dict{String,Any}(
            "algorithm" => "KrylovKit.Arnoldi",
            "converged" => Int(info.converged),
            "numiter" => Int(info.numiter),
            "numops" => Int(info.numops),
            "normres" => normres,
            "maximum_iterations" => DEFAULT_MAXITER,
            "eager" => false,
            "matrix_reused_for_entire_solve" => true,
            "scalar_lanczos_rejected_reason" =>
                "N=7 screening certified only 6/9 required low-energy states",
        )
        gpu = Dict{String,Any}(
            "device_name" => string(CUDA.name(CUDA.device())),
            "device_uuid" => string(CUDA.uuid(CUDA.device())),
            "runtime_version" => string(CUDA.runtime_version()),
            "available_before_solve_bytes" => available,
            "available_before_solve_mib" => available / 2.0^20,
            "windows_file_compiler_log_capture" =>
                WINDOWS_CUDA_COMPILER_CAPTURE_INSTALLED,
            "operator_transfer_seconds" => gpu_transfer_seconds,
            "device_to_host_seconds" => device_to_host_seconds,
            "process_pool_high_water" => _cuda_pool_high_water(),
            "solver_info" => solver_info,
        )
        (host_values, host_vectors, eigensolve_seconds)
    end

    post_started = time_ns()
    all(isfinite, raw_values) && all(isfinite, raw_vectors) ||
        error("eigensolver returned nonfinite data")
    order = sortperm(raw_values)
    penalty_values, vectors, subspace_refinement = _rayleigh_ritz_subspace(
        penalty_operator, raw_values[order], raw_vectors[:, order])
    penalty_values, vectors, prefix_certification = _certified_low_energy_prefix(
        penalty_operator, penalty_values, vectors;
        minimum_states=nev + 1, tolerance=RETURNED_RESIDUAL_TOL)
    refinement = if fast_cuda
        Dict{String,Any}(
            "method" => "omitted C2 refinement in physical-fast path",
            "reason" => "published H and L2 full-space residual gates are authoritative",
            "c2_operator_constructed" => false,
        )
    else
        _, report = refine_eigensystem!(penalty_values, vectors,
            penalty_operator, model.l2mat, model.c2mat;
            eig_tol=Float64(eig_tol), energy_tol=BOUNDARY_TOL,
            l2_tol=LABEL_TOL, residual_tol=RETURNED_RESIDUAL_TOL)
        report
    end
    order = sortperm(penalty_values)
    penalty_values = penalty_values[order]
    vectors = vectors[:, order]
    gram_defect = opnorm(vectors' * vectors - I, 2)
    gram_defect <= PUBLISHED_RESIDUAL_TOL || error("returned eigensystem lost orthogonality: $gram_defect")
    records = _state_records(H, L2, penalty_values, vectors, Float64(penalty))
    target = sort!(filter(record -> record["ell"] == ell, records);
        by=record -> record["energy"])
    length(target) >= nev + 1 || error(
        "penalty solve captured only $(length(target)) target-L states; increase solve_states")
    published = target[1:nev]
    maximum(record["relative_h_residual"] for record in published) <= PUBLISHED_RESIDUAL_TOL ||
        error("published H residual exceeds $PUBLISHED_RESIDUAL_TOL")
    maximum(record["relative_l2_residual"] for record in published) <= PUBLISHED_RESIDUAL_TOL ||
        error("published L2 residual exceeds $PUBLISHED_RESIDUAL_TOL")
    maximum(record["penalty_identity_relative_error"] for record in published) <=
        PUBLISHED_RESIDUAL_TOL || error("published penalty identity exceeds $PUBLISHED_RESIDUAL_TOL")
    boundary_gap = target[nev + 1]["energy"] - target[nev]["energy"]
    boundary_continues = abs(boundary_gap) <= BOUNDARY_TOL
    non_target = filter(record -> record["ell"] != ell, records)
    postprocess_seconds = (time_ns() - post_started) / 1e9
    total_compute_seconds = (time_ns() - compute_started) / 1e9

    report = Dict{String,Any}(
        "schema_version" => "o5-exact-l-sparse-penalty-pilot-v1",
        "status" => "computed",
        "generated_utc" => utc_now(),
        "model" => "O(5) fuzzy-sphere",
        "N" => Int(N),
        "sector" => String(sector),
        "target_ell" => Int(ell),
        "target_l2" => Int(ell * (ell + 1)),
        "method" => fast_cuda ?
            "physical-fast sparse full-m-scheme H + mu*L2 CUDA oracle" :
            "sparse full-m-scheme H + mu*L2 target-L oracle",
        "claim_scope" => "physical target-L spectrum; no native exact-L basis or reduced-operator memory claim",
        "backend" => string(backend),
        "solver" => backend == :cpu ? "safe FuzzifiED native ARPACK" :
            "direct KrylovKit Arnoldi over resident CUDA.CUSPARSE CSC",
        "penalty" => Float64(penalty),
        "full_mscheme_dimension" => dim,
        "dimension_census_performed" => census !== nothing,
        "target_exact_l_dimension" => census === nothing ? nothing :
            census["target_exact_l_dimension"],
        "vector_dimension_reduction_factor_if_native" => census === nothing ? nothing :
            census["vector_dimension_reduction_factor"],
        "penalty_operator_nnz" => penalty_operator isa SparseMatrixCSC ?
            nnz(penalty_operator) : Int(penalty_operator.nel),
        "penalty_operator_storage" => penalty_storage,
        "requested_states" => Int(nev),
        "solve_states" => Int(solve_states),
        "returned_states" => length(records),
        "captured_target_states" => length(target),
        "effective_ncv" => actual_ncv,
        "eig_tol" => Float64(eig_tol),
        "census_seconds" => census_seconds,
        "build_seconds" => build_seconds,
        "gpu_operator_transfer_seconds" => gpu_transfer_seconds,
        "solve_seconds" => solve_seconds,
        "device_to_host_seconds" => device_to_host_seconds,
        "postprocess_seconds" => postprocess_seconds,
        "total_compute_seconds" => total_compute_seconds,
        "returned_gram_defect" => gram_defect,
        "returned_subspace_rayleigh_ritz" => subspace_refinement,
        "low_energy_prefix_certification" => prefix_certification,
        "degeneracy_refinement" => refinement,
        "max_published_h_residual" => maximum(record["relative_h_residual"] for record in published),
        "max_published_l2_residual" => maximum(record["relative_l2_residual"] for record in published),
        "max_published_penalty_identity_error" => maximum(
            record["penalty_identity_relative_error"] for record in published),
        "cutoff_gap_to_target_tail" => boundary_gap,
        "cutoff_cluster_continues" => boundary_continues,
        "target_capture_certified" => true,
        "minimum_returned_non_target_penalty_eigenvalue" => isempty(non_target) ? nothing :
            minimum(record["penalty_eigenvalue"] for record in non_target),
        "gpu_memory_estimate" => backend == :cuda ? memory : nothing,
        "gpu" => gpu,
        "native_exact_l_basis" => false,
        "reduced_gpu_operator" => false,
    )
    return (report=report, published=published, returned=records)
end

function write_penalty_outputs(result, output_dir::AbstractString)
    output = abspath(output_dir)
    if ispath(output)
        isdir(output) || error("output exists and is not a directory: $output")
        allowed = Set(["run.stdout.log", "run.stderr.log"])
        all(entry -> entry in allowed, readdir(output)) ||
            error("output directory contains stale artifacts: $output")
    else
        mkpath(output)
    end
    summary_path = joinpath(output, "summary.json")
    spectrum_path = joinpath(output, "exact_l_spectrum.csv")
    write_json(summary_path, result.report)
    open(spectrum_path, "w") do io
        println(io, "N,sector,L,state,energy,penalty_eigenvalue,relative_h_residual,relative_l2_residual,penalty_identity_relative_error,backend")
        for (state, record) in enumerate(result.published)
            @printf(io, "%d,%s,%d,%d,%.17g,%.17g,%.17g,%.17g,%.17g,%s\n",
                result.report["N"], result.report["sector"], result.report["target_ell"],
                state, record["energy"], record["penalty_eigenvalue"],
                record["relative_h_residual"], record["relative_l2_residual"],
                record["penalty_identity_relative_error"], result.report["backend"])
        end
    end
    return (summary=summary_path, spectrum=spectrum_path)
end

end # module
