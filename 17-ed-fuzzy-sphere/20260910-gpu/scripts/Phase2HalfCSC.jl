module Phase2HalfCSC

using CUDA
using LinearAlgebra
using SHA
using SparseArrays

export HalfCSC, half_csc, validate_half_csc, reconstruct_full,
       backend_identity, backend_namespace, prepare_backend, apply_backend,
       apply_backend_with_timings, CPUBackend, UpstreamCUDABackend,
       ResidentHalfCSCCUDABackend, validate_phase2_receipt!,
       PHASE2_FIXTURE_IDS, PHASE2_VECTOR_IDS, phase2_fixtures, phase2_vectors,
       phase2_contract_sha256

const CPU_BACKEND_ID = "julia-sparsearrays-full-csc-cpu-fp64-reference-v1"
const CPU_NAMESPACE = "phase2/o5-vector-highest-weight-v1/cpu-full-csc-fp64-v1"
const UPSTREAM_CUDA_BACKEND_ID = "cuda-jl-5.11.3-cusparse-full-csc-fp64-reference-v1"
const UPSTREAM_CUDA_NAMESPACE = "phase2/o5-vector-highest-weight-v1/upstream-full-csc-cuda-fp64-v1"
const HALF_CSC_CUDA_BACKEND_ID = "project-resident-lower-half-csc-cuda-atomic-fp64-v1"
const HALF_CSC_CUDA_NAMESPACE = "phase2/o5-vector-highest-weight-v1/resident-lower-half-csc-cuda-atomic-fp64-v1"
const PHASE2_FIXTURE_IDS = ["diagonal-4", "offdiagonal-2", "tridiagonal-5",
    "empty-columns-6", "zero-3"]
const PHASE2_VECTOR_IDS = ["random-1", "random-2", "random-3", "zeros", "ones",
    "alternating-sign", "first-basis", "last-basis"]
const PHASE2_SECTORS = ["00p", "00m", "10p", "10m", "20p", "20m", "11m"]
const SHA256_RE = r"^[0-9a-f]{64}$"
const PHASE2_CONTRACT_PATH = normpath(joinpath(@__DIR__, "..", "docs", "ai",
    "phase2-half-csc-contract.json"))

function phase2_contract_sha256()
    isfile(PHASE2_CONTRACT_PATH) || error("Phase 2 contract is missing")
    bytes2hex(sha256(read(PHASE2_CONTRACT_PATH)))
end

_integer(x) = x isa Integer && !(x isa Bool)
_finite_nonnegative(x) = x isa Real && !(x isa Bool) && isfinite(x) && x >= 0
_sha256(x) = x isa AbstractString && occursin(SHA256_RE, x)

"Canonical one-based lower-triangle half-CSC storage for a real symmetric matrix."
struct HalfCSC
    n::UInt32
    colptr::Vector{UInt64}
    rowid::Vector{UInt32}
    values::Vector{Float64}

    function HalfCSC(n_raw::Integer, colptr_raw::AbstractVector{UInt64},
            rowid_raw::AbstractVector{<:Integer}, values_raw::AbstractVector)
        n_raw isa Bool && error("matrix dimension cannot be Bool")
        n_big = BigInt(n_raw)
        1 <= n_big <= BigInt(typemax(UInt32)) ||
            error("matrix dimension exceeds UInt32 or is nonpositive")
        eltype(rowid_raw) === Bool && error("row indices cannot be Bool")
        eltype(values_raw) === Float64 || error("half-CSC values must be Float64")
        n = Int(n_raw)
        length(colptr_raw) == n + 1 || error("colptr length must be n+1")
        nnz_half = length(values_raw)
        BigInt(nnz_half) + 1 <= BigInt(typemax(UInt64)) ||
            error("nnz+1 exceeds UInt64")
        length(rowid_raw) == nnz_half || error("row/value length mismatch")
        colptr_raw[1] == UInt64(1) || error("colptr must be one-based")
        colptr_raw[end] == UInt64(nnz_half) + UInt64(1) ||
            error("colptr terminal pointer mismatch")
        limit = UInt64(nnz_half) + UInt64(1)
        for p in colptr_raw
            UInt64(1) <= p <= limit || error("colptr outside payload")
        end
        all(colptr_raw[i] <= colptr_raw[i + 1] for i in 1:n) ||
            error("colptr must be nondecreasing")
        all(isfinite, values_raw) || error("half-CSC values must be finite")
        all(!iszero, values_raw) || error("explicit stored zeros are noncanonical")

        rows = Vector{UInt32}(undef, nnz_half)
        for j in 1:n
            previous = UInt32(0)
            firstk = Int(colptr_raw[j])
            lastk = Int(colptr_raw[j + 1]) - 1
            for k in firstk:lastk
                raw = rowid_raw[k]
                raw isa Bool && error("row index cannot be Bool")
                row_big = BigInt(raw)
                1 <= row_big <= n_big || error("row index out of range")
                row_big >= j || error("upper-triangle entry in lower half storage")
                row_big <= BigInt(typemax(UInt32)) || error("row index exceeds UInt32")
                row = UInt32(raw)
                row > previous || error("rows must be strictly increasing within a column")
                rows[k] = row
                previous = row
            end
        end
        new(UInt32(n_raw), Vector{UInt64}(colptr_raw), rows, Vector{Float64}(values_raw))
    end
end

function validate_half_csc(h::HalfCSC)
    checked = HalfCSC(h.n, h.colptr, h.rowid, h.values)
    checked.n == h.n && checked.colptr == h.colptr && checked.rowid == h.rowid &&
        checked.values == h.values || error("half-CSC validation changed payload")
    h
end

"Convert an exactly symmetric Float64 full CSC matrix to canonical lower-half storage."
function half_csc(A::SparseMatrixCSC{Float64})
    size(A, 1) == size(A, 2) || error("matrix must be square")
    size(A, 1) >= 1 || error("matrix dimension must be positive")
    size(A, 1) <= typemax(UInt32) || error("matrix dimension exceeds UInt32")
    all(isfinite, A.nzval) || error("full matrix values must be finite")
    all(!iszero, A.nzval) || error("explicit stored zeros are noncanonical")
    A == transpose(A) || error("full matrix must be exactly symmetric")
    n = size(A, 1)
    colptr = UInt64[1]
    rows = UInt32[]
    vals = Float64[]
    for j in 1:n
        for k in nzrange(A, j)
            i = A.rowval[k]
            if i >= j
                push!(rows, UInt32(i))
                push!(vals, A.nzval[k])
            end
        end
        push!(colptr, UInt64(length(vals)) + UInt64(1))
    end
    HalfCSC(n, colptr, rows, vals)
end

"Materialize the symmetric full matrix for the independent CPU oracle only."
function reconstruct_full(h::HalfCSC)
    validate_half_csc(h)
    rows = Int[]
    cols = Int[]
    vals = Float64[]
    n = Int(h.n)
    for j in 1:n
        for k in Int(h.colptr[j]):Int(h.colptr[j + 1] - UInt64(1))
            i, value = Int(h.rowid[k]), h.values[k]
            push!(rows, i); push!(cols, j); push!(vals, value)
            if i != j
                push!(rows, j); push!(cols, i); push!(vals, value)
            end
        end
    end
    sparse(rows, cols, vals, n, n)
end

function _fixture(id::String, n::Int, colptr, rowid, values)
    half = HalfCSC(n, colptr, rowid, values)
    (id=id, half=half, full=reconstruct_full(half))
end

function phase2_fixtures()
    Dict(
        "diagonal-4" => _fixture("diagonal-4", 4, UInt64[1,2,3,4,5],
            UInt32[1,2,3,4], Float64[2,-1,3,4]),
        "offdiagonal-2" => _fixture("offdiagonal-2", 2, UInt64[1,2,2],
            UInt32[2], Float64[5]),
        "tridiagonal-5" => _fixture("tridiagonal-5", 5, UInt64[1,3,5,7,9,10],
            UInt32[1,2,2,3,3,4,4,5,5], Float64[2,-1,3,2,5,-3,7,4,11]),
        "empty-columns-6" => _fixture("empty-columns-6", 6, UInt64[1,3,3,4,4,5,5],
            UInt32[4,6,5,6], Float64[1,2,-3,4]),
        "zero-3" => _fixture("zero-3", 3, UInt64[1,1,1,1], UInt32[], Float64[]),
    )
end

@inline function _splitmix64(state::UInt64)
    state += 0x9e3779b97f4a7c15
    z = state
    z = (z ⊻ (z >> 30)) * 0xbf58476d1ce4e5b9
    z = (z ⊻ (z >> 27)) * 0x94d049bb133111eb
    return state, z ⊻ (z >> 31)
end

function _fixture_seed(id::String)
    index = findfirst(==(id), PHASE2_FIXTURE_IDS)
    index === nothing && error("unknown Phase 2 fixture: $id")
    UInt64(0x503248414c464353) ⊻ UInt64(index)
end

function phase2_vectors(id::String)
    fixtures = phase2_fixtures()
    haskey(fixtures, id) || error("unknown Phase 2 fixture: $id")
    n = Int(fixtures[id].half.n)
    result = Dict{String,Vector{Float64}}()
    state = _fixture_seed(id)
    for r in 1:3
        vector = Vector{Float64}(undef, n)
        for i in 1:n
            state, bits = _splitmix64(state)
            unit = Float64(bits >> 11) * 0x1.0p-53
            vector[i] = 2 * unit - 1
        end
        result["random-$r"] = vector
    end
    result["zeros"] = zeros(Float64, n)
    result["ones"] = ones(Float64, n)
    result["alternating-sign"] = [isodd(i) ? 1.0 : -1.0 for i in 1:n]
    first_basis = zeros(Float64, n); first_basis[1] = 1
    last_basis = zeros(Float64, n); last_basis[end] = 1
    result["first-basis"] = first_basis
    result["last-basis"] = last_basis
    result
end

abstract type AbstractPhase2Backend end
struct CPUBackend{Ti<:Integer} <: AbstractPhase2Backend
    matrix::SparseMatrixCSC{Float64,Ti}
    setup_seconds::Float64
end
struct UpstreamCUDABackend{T} <: AbstractPhase2Backend
    matrix::T
    n::Int
    setup_seconds::Float64
end
struct ResidentHalfCSCCUDABackend{CP,RI,V} <: AbstractPhase2Backend
    n::UInt32
    colptr::CP
    rowid::RI
    values::V
    setup_seconds::Float64
end

function backend_identity(selector::Symbol)
    selector === :cpu && return CPU_BACKEND_ID
    selector === :upstream_cuda && return UPSTREAM_CUDA_BACKEND_ID
    selector === :half_csc_cuda && return HALF_CSC_CUDA_BACKEND_ID
    error("unsupported Phase 2 backend selector: $selector")
end
backend_identity(::CPUBackend) = CPU_BACKEND_ID
backend_identity(::UpstreamCUDABackend) = UPSTREAM_CUDA_BACKEND_ID
backend_identity(::ResidentHalfCSCCUDABackend) = HALF_CSC_CUDA_BACKEND_ID

function backend_namespace(selector::Symbol)
    selector === :cpu && return CPU_NAMESPACE
    selector === :upstream_cuda && return UPSTREAM_CUDA_NAMESPACE
    selector === :half_csc_cuda && return HALF_CSC_CUDA_NAMESPACE
    error("unsupported Phase 2 backend selector: $selector")
end
backend_namespace(::CPUBackend) = CPU_NAMESPACE
backend_namespace(::UpstreamCUDABackend) = UPSTREAM_CUDA_NAMESPACE
backend_namespace(::ResidentHalfCSCCUDABackend) = HALF_CSC_CUDA_NAMESPACE

function _validate_full(A::SparseMatrixCSC{Float64})
    size(A, 1) == size(A, 2) || error("matrix must be square")
    all(isfinite, A.nzval) || error("matrix values must be finite")
    all(!iszero, A.nzval) || error("explicit stored zeros are noncanonical")
    A == transpose(A) || error("matrix must be exactly symmetric")
    A
end

function prepare_backend(A::SparseMatrixCSC{Float64}, selector::Symbol)
    setup0 = time_ns()
    _validate_full(A)
    if selector === :cpu
        matrix = copy(A)
        return CPUBackend(matrix, _seconds(setup0, time_ns()))
    end
    selector in (:streamed_half_csc_cuda, :matrix_free_cuda) &&
        error("backend $selector is reserved but disabled by the Phase 2 v1 contract")
    selector in (:upstream_cuda, :half_csc_cuda) ||
        error("unknown Phase 2 backend selector: $selector")
    CUDA.functional() || error("requested CUDA backend is unavailable; CPU fallback is prohibited")
    CUDA.allowscalar(false)
    if selector === :upstream_cuda
        matrix = CUDA.CUSPARSE.CuSparseMatrixCSC(A)
        CUDA.synchronize()
        return UpstreamCUDABackend(matrix, size(A, 1), _seconds(setup0, time_ns()))
    end
    h = half_csc(A)
    colptr, rowid, values = CuArray(h.colptr), CuArray(h.rowid), CuArray(h.values)
    CUDA.synchronize()
    ResidentHalfCSCCUDABackend(h.n, colptr, rowid, values, _seconds(setup0, time_ns()))
end

function _validate_host_vector(x, n::Integer)
    x isa Vector{Float64} || error("Phase 2 host input must be Vector{Float64}")
    length(x) == n || error("input dimension mismatch")
    all(isfinite, x) || error("input contains nonfinite values")
    x
end

function apply_backend(backend::CPUBackend, x)
    _validate_host_vector(x, size(backend.matrix, 2))
    y = backend.matrix * x
    all(isfinite, y) || error("CPU matvec produced nonfinite values")
    Vector{Float64}(y)
end

function apply_backend(backend::UpstreamCUDABackend, x)
    apply_backend_with_timings(backend, x).y
end

function apply_backend(backend::ResidentHalfCSCCUDABackend, x)
    apply_backend_with_timings(backend, x).y
end

function _half_csc_kernel!(y, colptr, rowid, values, x, n)
    column = (blockIdx().x - 1) * blockDim().x + threadIdx().x
    if column <= n
        firstk = Int(colptr[column])
        lastk = Int(colptr[column + 1]) - 1
        k = firstk
        while k <= lastk
            row = Int(rowid[k])
            value = values[k]
            CUDA.@atomic y[row] += value * x[column]
            if row != column
                CUDA.@atomic y[column] += value * x[row]
            end
            k += 1
        end
    end
    return
end

function _apply_device!(y::CuVector{Float64}, backend::ResidentHalfCSCCUDABackend,
        x::CuVector{Float64})
    n = Int(backend.n)
    length(x) == n == length(y) || error("device vector dimension mismatch")
    fill!(y, 0.0)
    threads = 256
    blocks = cld(n, threads)
    CUDA.@cuda threads=threads blocks=blocks _half_csc_kernel!(y, backend.colptr,
        backend.rowid, backend.values, x, n)
    y
end

_seconds(a::UInt64, b::UInt64) = Float64(b - a) / 1e9

function apply_backend_with_timings(backend::CPUBackend, x)
    _validate_host_vector(x, size(backend.matrix, 2))
    total0 = time_ns(); kernel0 = time_ns()
    y = Vector{Float64}(backend.matrix * x)
    kernel1 = time_ns(); total1 = time_ns()
    all(isfinite, y) || error("CPU matvec produced nonfinite values")
    (y=y, timings=(setup_seconds=backend.setup_seconds, h2d_seconds=0.0,
        kernel_seconds=_seconds(kernel0, kernel1), d2h_seconds=0.0,
        total_seconds=backend.setup_seconds + _seconds(total0, total1)))
end

function apply_backend_with_timings(backend::UpstreamCUDABackend, x)
    _validate_host_vector(x, backend.n)
    CUDA.functional() || error("requested CUDA backend is unavailable; CPU fallback is prohibited")
    total0 = time_ns(); h0 = time_ns(); dx = CuArray(x); CUDA.synchronize(); h1 = time_ns()
    k0 = time_ns(); dy = backend.matrix * dx; CUDA.synchronize(); k1 = time_ns()
    d0 = time_ns(); y = Array(dy); d1 = time_ns(); total1 = time_ns()
    all(isfinite, y) || error("upstream CUDA matvec produced nonfinite values")
    (y=Vector{Float64}(y), timings=(setup_seconds=backend.setup_seconds,
        h2d_seconds=_seconds(h0,h1), kernel_seconds=_seconds(k0,k1),
        d2h_seconds=_seconds(d0,d1), total_seconds=backend.setup_seconds + _seconds(total0,total1)))
end

function apply_backend_with_timings(backend::ResidentHalfCSCCUDABackend, x)
    n = Int(backend.n)
    _validate_host_vector(x, n)
    CUDA.functional() || error("requested CUDA backend is unavailable; CPU fallback is prohibited")
    total0 = time_ns(); h0 = time_ns()
    dx = CuArray(x); dy = CUDA.zeros(Float64, n); CUDA.synchronize(); h1 = time_ns()
    k0 = time_ns(); _apply_device!(dy, backend, dx); CUDA.synchronize(); k1 = time_ns()
    d0 = time_ns(); y = Array(dy); d1 = time_ns(); total1 = time_ns()
    all(isfinite, y) || error("half-CSC CUDA matvec produced nonfinite values")
    (y=Vector{Float64}(y), timings=(setup_seconds=backend.setup_seconds,
        h2d_seconds=_seconds(h0,h1), kernel_seconds=_seconds(k0,k1),
        d2h_seconds=_seconds(d0,d1), total_seconds=backend.setup_seconds + _seconds(total0,total1)))
end

function _exact_keys(d::AbstractDict, required, label)
    Set(String.(keys(d))) == Set(required) || error("$label keys do not exactly match contract")
    d
end

function _expect(d::AbstractDict, key::String, expected, label)
    haskey(d, key) && d[key] == expected || error("$label field $key mismatch")
end

function _required_cases(stage::String)
    stage in ("P2-F0", "P2-F1") && return copy(PHASE2_FIXTURE_IDS)
    stage == "P2-N4" && return ["N4-$tag" for tag in PHASE2_SECTORS]
    stage == "P2-N6" && return ["N6-$tag" for tag in PHASE2_SECTORS]
    error("unknown Phase 2 validation stage")
end

function _completed_stages(stage::String)
    stage == "P2-F0" && return ["P2-F0"]
    stage == "P2-F1" && return ["P2-F0", "P2-F1"]
    stage == "P2-N4" && return ["P2-F0", "P2-F1", "P2-N4"]
    stage == "P2-N6" && return ["P2-F0", "P2-F1", "P2-N4", "P2-N6"]
    error("unknown Phase 2 validation stage")
end

function validate_phase2_receipt!(r::AbstractDict;
        expected_contract_sha256::AbstractString=phase2_contract_sha256())
    top = ("schema_version","status","validation_stage","backend_selector",
        "contract_sha256","backend_id","namespace","precision","index_types",
        "matrix_identities","environment","provenance","coverage",
        "execution_attestation","timings","memory","comparisons","failures")
    _exact_keys(r, top, "Phase 2 receipt")
    _expect(r,"schema_version","phase2-half-csc-poc-receipt-v1","receipt")
    status = r["status"]; status in ("computed_unvalidated", "failed") || error("invalid receipt status")
    stage = r["validation_stage"]; stage isa String || error("stage must be a string")
    cases = _required_cases(stage)
    selector_text = r["backend_selector"]; selector_text isa String || error("selector must be a string")
    selector = Symbol(selector_text)
    expected_id, expected_namespace = backend_identity(selector), backend_namespace(selector)
    _expect(r,"backend_id",expected_id,"receipt"); _expect(r,"namespace",expected_namespace,"receipt")
    _sha256(r["contract_sha256"]) || error("malformed contract SHA-256")
    r["contract_sha256"] == lowercase(expected_contract_sha256) ||
        error("receipt contract SHA-256 mismatch")

    precision = r["precision"]
    _exact_keys(precision,("value_type","input_type","output_type","arithmetic"),"precision")
    for key in ("value_type","input_type","output_type"); _expect(precision,key,"Float64","precision") end
    _expect(precision,"arithmetic","FP64","precision")
    indices = r["index_types"]
    _exact_keys(indices,("colptr","rowid","origin"),"index types")
    _expect(indices,"colptr","UInt64","index types"); _expect(indices,"rowid","UInt32","index types")
    _expect(indices,"origin",1,"index types")

    identities = r["matrix_identities"]; identities isa AbstractDict || error("matrix identities must be an object")
    Set(String.(keys(identities))) == Set(cases) || error("matrix identity case set mismatch")
    synthetic = stage in ("P2-F0","P2-F1")
    for case in cases
        identity = identities[case]
        _exact_keys(identity,("dimension","stored_nnz","directed_nnz","basis_sha256","full_matrix_sha256","half_payload_sha256"),"matrix identity")
        _integer(identity["dimension"]) && 1 <= identity["dimension"] <= typemax(UInt32) || error("invalid identity dimension")
        for key in ("stored_nnz","directed_nnz")
            _integer(identity[key]) && identity[key] >= 0 || error("invalid identity $key")
            BigInt(identity[key]) <= BigInt(typemax(UInt64)) - 1 ||
                error("identity $key exceeds UInt64 pointer contract")
        end
        stored, directed = BigInt(identity["stored_nnz"]), BigInt(identity["directed_nnz"])
        stored <= directed <= 2stored || error("stored/directed nnz relation is impossible")
        if synthetic
            identity["basis_sha256"] == "not-applicable" ||
                error("synthetic matrix identity must use basis_sha256=not-applicable")
        else
            _sha256(identity["basis_sha256"]) || error("invalid basis SHA-256")
        end
        _sha256(identity["full_matrix_sha256"]) || error("invalid full-matrix SHA-256")
        _sha256(identity["half_payload_sha256"]) || error("invalid half-payload SHA-256")
    end

    environment = r["environment"]
    _exact_keys(environment,("julia_version","cuda_jl_version","fuzzified_version","krylovkit_version","cuda_driver_runtime","cuda_functional","device"),"environment")
    for key in ("julia_version","cuda_jl_version","fuzzified_version","krylovkit_version","cuda_driver_runtime")
        environment[key] isa AbstractString && !isempty(environment[key]) || error("invalid environment $key")
    end
    environment["cuda_functional"] isa Bool || error("cuda_functional must be Bool")
    device = environment["device"]
    _exact_keys(device,("name","uuid","compute_capability"),"device")
    all(key -> device[key] isa AbstractString && !isempty(device[key]), ("name","uuid","compute_capability")) || error("invalid device identity")
    occursin(r"^[0-9]+\.[0-9]+$", device["compute_capability"]) ||
        error("invalid compute capability")

    provenance = r["provenance"]
    _exact_keys(provenance,("git_branch","git_head","git_status","source_manifest_sha256","project_sha256","manifest_sha256","test_command","stdout_sha256","stderr_sha256","artifact_sha256","process"),"provenance")
    provenance["git_branch"] isa AbstractString && !isempty(provenance["git_branch"]) || error("missing Git branch")
    provenance["git_head"] isa AbstractString && occursin(r"^[0-9a-f]{40}$",provenance["git_head"]) || error("invalid Git HEAD")
    provenance["git_status"] isa AbstractVector || error("git_status must be an array")
    all(item -> item isa AbstractString, provenance["git_status"]) ||
        error("git_status entries must be strings")
    for key in ("source_manifest_sha256","project_sha256","manifest_sha256","stdout_sha256","stderr_sha256","artifact_sha256")
        _sha256(provenance[key]) || error("invalid provenance $key")
    end
    provenance["test_command"] isa AbstractString && !isempty(provenance["test_command"]) || error("missing test command")
    process = provenance["process"]
    _exact_keys(process,("pid","invocation_uuid","started_utc","ended_utc"),"process")
    _integer(process["pid"]) && process["pid"] > 0 || error("invalid PID")
    all(key -> process[key] isa AbstractString && !isempty(process[key]), ("invocation_uuid","started_utc","ended_utc")) || error("invalid process identity")

    coverage = r["coverage"]
    _exact_keys(coverage,("completed_stages","fixture_ids","sector_tags","vector_case_count","bilinear_case_count","repeat_count","comparison_count","exact_structure_pass"),"coverage")
    coverage["completed_stages"] == _completed_stages(stage) || error("stage prerequisite coverage mismatch")
    coverage["fixture_ids"] == PHASE2_FIXTURE_IDS || error("fixture coverage mismatch")
    expected_sectors = synthetic ? String[] : PHASE2_SECTORS
    coverage["sector_tags"] == expected_sectors || error("sector coverage mismatch")
    for (key,value) in (("vector_case_count",8),("bilinear_case_count",3),("repeat_count",3),("comparison_count",8*length(cases)))
        coverage[key] == value || error("coverage $key mismatch")
    end
    coverage["exact_structure_pass"] isa Bool || error("exact_structure_pass must be Bool")

    execution = r["execution_attestation"]
    _exact_keys(execution,("executed_backend","scalar_indexing","unified_memory_fallback","host_compute_fallback","full_matrix_materialized","cache_io"),"execution attestation")
    execution["executed_backend"] == selector_text || error("executed backend mismatch")
    for key in ("scalar_indexing","unified_memory_fallback","host_compute_fallback","full_matrix_materialized","cache_io")
        execution[key] isa Bool || error("execution $key must be Bool")
    end

    timings = r["timings"]
    _exact_keys(timings,("setup_seconds","h2d_seconds","kernel_seconds","d2h_seconds","total_seconds"),"timings")
    all(key -> _finite_nonnegative(timings[key]), keys(timings)) || error("invalid timing")
    memory = r["memory"]
    _exact_keys(memory,("external_peak_total_used_mib","limit_mib","target_pid_sample_count","pass"),"memory")
    _finite_nonnegative(memory["external_peak_total_used_mib"]) || error("invalid memory peak")
    memory["limit_mib"] == 7372.8 || error("memory limit mismatch")
    _integer(memory["target_pid_sample_count"]) && memory["target_pid_sample_count"] >= 0 || error("invalid PID sample count")
    memory["pass"] isa Bool || error("memory pass must be Bool")

    comparisons = r["comparisons"]; comparisons isa AbstractDict || error("comparisons must be an object")
    required_comparisons = Set("$case|$vector" for case in cases for vector in PHASE2_VECTOR_IDS)
    Set(String.(keys(comparisons))) == required_comparisons || error("comparison cross-product mismatch")
    expected_reference = selector === :cpu ? ("dense_cpu_oracle",) : selector === :upstream_cuda ? ("cpu",) : ("cpu","upstream_cuda")
    for comparison in values(comparisons)
        _exact_keys(comparison,("reference_backend","candidate_backend","matvec_relative_error","hermiticity_bilinear_defect","repeat_relative_spread","pass"),"comparison")
        comparison["reference_backend"] in expected_reference || error("comparison reference backend mismatch")
        comparison["candidate_backend"] == selector_text || error("comparison candidate backend mismatch")
        for key in ("matvec_relative_error","hermiticity_bilinear_defect","repeat_relative_spread")
            _finite_nonnegative(comparison[key]) || error("invalid comparison metric")
        end
        comparison["pass"] isa Bool || error("comparison pass must be Bool")
    end
    r["failures"] isa AbstractVector || error("failures must be an array")
    all(item -> item isa AbstractString && !isempty(item), r["failures"]) ||
        error("failure entries must be nonempty strings")

    if status == "computed_unvalidated"
        if stage == "P2-F0"
            selector === :cpu || error("P2-F0 success is restricted to the CPU oracle")
        else
            selector in (:upstream_cuda,:half_csc_cuda) ||
                error("CUDA comparison stages require a CUDA candidate backend")
        end
        isempty(r["failures"]) || error("successful receipt has failures")
        isempty(provenance["git_status"]) || error("successful formal receipt must bind a clean Git state")
        coverage["exact_structure_pass"] || error("exact structure gate failed")
        !execution["scalar_indexing"] || error("scalar indexing is prohibited")
        !execution["unified_memory_fallback"] || error("unified-memory fallback is prohibited")
        !execution["host_compute_fallback"] || error("host-compute fallback is prohibited")
        !execution["cache_io"] || error("cache I/O is prohibited")
        selector === :half_csc_cuda && execution["full_matrix_materialized"] &&
            error("half-CSC CUDA path materialized the full matrix")
        memory["external_peak_total_used_mib"] <= 7372.8 && memory["pass"] || error("device-memory gate failed")
        timings["setup_seconds"] > 0 || error("successful receipt requires measured setup time")
        timings["kernel_seconds"] > 0 || error("successful receipt requires measured kernel/compute time")
        timings["total_seconds"] > 0 || error("successful receipt requires measured total time")
        if selector in (:upstream_cuda,:half_csc_cuda)
            environment["cuda_functional"] || error("successful CUDA receipt requires functional CUDA")
            memory["target_pid_sample_count"] >= 1 || error("successful CUDA receipt lacks PID-bound telemetry")
            timings["h2d_seconds"] > 0 || error("successful CUDA receipt requires measured H2D time")
            timings["d2h_seconds"] > 0 || error("successful CUDA receipt requires measured D2H time")
        end
        for comparison in values(comparisons)
            comparison["matvec_relative_error"] <= 1e-12 || error("matvec gate failed")
            comparison["hermiticity_bilinear_defect"] <= 1e-12 || error("bilinear gate failed")
            comparison["repeat_relative_spread"] <= 1e-12 || error("repeat gate failed")
            comparison["pass"] || error("comparison pass is false")
        end
    else
        !isempty(r["failures"]) || error("failed receipt requires a nonempty failure list")
    end
    r
end

end # module
