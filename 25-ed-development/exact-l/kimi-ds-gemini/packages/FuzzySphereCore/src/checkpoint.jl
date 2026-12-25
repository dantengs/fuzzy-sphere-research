module StrictRegressionOracle
using LinearAlgebra

export strict_dense_reference, verify_representation, compute_fingerprint, verify_checkpoint_integrity

const CHECKPOINT_SCHEMA_VERSION = 3

"""
    strict_dense_reference(H, C; target_casimir=0, nev=nothing, max_dimension=256,
                           casimir_atol=1e-9, h_atol=1e-9, hermitian_rtol=1e-12)

不可动摇的严格参考标准 (Gold Standard Oracle)：
- 针对输入维度和是否 Hermitian 进行严格验证；
- 在 C 的谱中严格按 casimir_atol 筛选目标表示子空间；
- 候选不足时严格报错（绝不替补非目标态）；
- 检验 H 是否保目标空间 (leakage <= h_atol)；
- 计算全残差 ||H v - E v|| <= h_atol 和 ||C v - c0 v|| <= casimir_atol；
- 校验基矢的正交归一性；
- 原生支持 ComplexF64 复 Hermitian 矩阵。
"""
function strict_dense_reference(H::AbstractMatrix, C::AbstractMatrix;
                                target_casimir::Real=0.0,
                                nev::Union{Nothing,Int}=nothing,
                                max_dimension::Int=256,
                                casimir_atol::Real=1e-9,
                                h_atol::Real=1e-9,
                                hermitian_rtol::Real=1e-12)
    n = size(H, 1)
    size(H) == (n,n) && size(C) == (n,n) || throw(DimensionMismatch("H and C must be equally sized square matrices"))
    0 < n <= max_dimension || throw(ArgumentError("dense oracle limited to dimension $max_dimension; received $n"))
    isfinite(target_casimir) || throw(ArgumentError("target_casimir must be finite"))
    all(x -> isfinite(x) && x > 0, (casimir_atol, h_atol, hermitian_rtol)) || throw(ArgumentError("tolerances must be finite and positive"))
    isnothing(nev) || 1 <= nev <= n || throw(ArgumentError("nev must lie in 1:dimension"))
    T = promote_type(Float64, eltype(H), eltype(C))
    A, B = Matrix{T}(H), Matrix{T}(C)
    all(isfinite, A) && all(isfinite, B) || throw(ArgumentError("operators contain nonfinite entries"))
    for (name, M) in (("H", A), ("C", B))
        norm(M - M') <= hermitian_rtol * max(norm(M), 1) || error("$name is not Hermitian within hermitian_rtol")
    end
    FC = eigen(Hermitian(B))
    selected = findall(x -> abs(x - target_casimir) <= casimir_atol, FC.values)
    d = length(selected)
    d > 0 || error("no target Casimir eigenstates; refusing to substitute other sectors")
    k = isnothing(nev) ? d : nev
    k <= d || error("InsufficientCandidates: requested $k target states but target sector has dimension $d")
    W = FC.vectors[:, selected]
    AW = A * W
    small = W' * AW
    leakage = opnorm(AW - W * small)
    leakage <= h_atol || error("H does not preserve target Casimir eigenspace: leakage=$leakage > h_atol=$h_atol")
    FH = eigen(Hermitian(small))
    E = FH.values[1:k]
    V = W * FH.vectors[:, 1:k]
    AV, BV = A * V, B * V
    h_residuals = [norm(AV[:, j] - E[j] * V[:, j]) for j in 1:k]
    casimir_residuals = [norm(BV[:, j] - target_casimir * V[:, j]) for j in 1:k]
    maximum(h_residuals) <= h_atol || error("Hamiltonian residual exceeds h_atol")
    maximum(casimir_residuals) <= casimir_atol || error("full Casimir residual exceeds casimir_atol")
    orthogonality_defect = norm(V' * V - I)
    orthogonality_defect <= 100eps(Float64) * max(n, k) || error("returned eigenvectors are not orthonormal")
    (; values=E, vectors=V, h_residuals, casimir_residuals,
       target_dimension=d, complete_target_sector=(k==d), leakage,
       orthogonality_defect, method=:strict_dense_reference)
end

"""全算符绝对残差表示认证：拒绝使用期望值替代全残差"""
function verify_representation(C::AbstractMatrix, v::AbstractVector, c0::Real, tol::Real)
    isfinite(tol) && tol >= 0 || return false
    norm_v = norm(v)
    norm_v > 0 || return false
    u = v / norm_v
    res = norm(C * u - c0 * u)
    return isfinite(res) && res <= tol
end

_fingerprint_atom(x::AbstractString) = "string:" * repr(String(x))
_fingerprint_atom(x::Symbol) = "symbol:" * String(x)
_fingerprint_atom(x::Bool) = x ? "bool:true" : "bool:false"
_fingerprint_atom(x::Integer) = "$(typeof(x)):$(x)"
_fingerprint_atom(x::AbstractFloat) = isfinite(x) ? "$(typeof(x)):$(repr(x))" : "$(typeof(x)):$(repr(x))"
_fingerprint_atom(x) = "$(typeof(x)):$(repr(x))"

"""
    compute_fingerprint(params::AbstractDict)

Create a deterministic fingerprint for every supplied request field. Numeric values
are encoded exactly; tolerance-based comparisons are intentionally not used.
"""
function compute_fingerprint(params::AbstractDict)
    pairs_sorted = sort!(collect(pairs(params)); by=p -> string(first(p)))
    return join(("$(string(k))=$(_fingerprint_atom(v))" for (k, v) in pairs_sorted), ";")
end

_status_is(value, expected::String) =
    (value isa Symbol && String(value) == expected) || (value isa AbstractString && String(value) == expected)

function _finite_real_vector(value)
    value isa AbstractVector || return false
    return all(x -> x isa Real && isfinite(x), value)
end

function _valid_result_payload(manifest::AbstractDict, payload::AbstractDict, requested::AbstractDict)
    values = get(payload, "values", nothing)
    residuals = get(payload, "residuals", nothing)
    c2_dev = get(payload, "c2_dev", nothing)
    casimir_residuals = get(payload, "casimir_residuals", nothing)
    vectors = get(payload, "vectors", nothing)
    all(_finite_real_vector, (values, residuals, c2_dev, casimir_residuals)) || return false
    vectors isa AbstractMatrix || return false
    all(x -> x isa Real && isfinite(x), vectors) || return false
    get(payload, "scalar_type", nothing) == get(requested, "scalar_type", nothing) || return false

    k = length(values)
    nev = get(requested, "nev", nothing)
    nev isa Integer && nev > 0 && k >= nev || return false
    all(length(x) == k for x in (residuals, c2_dev, casimir_residuals)) || return false
    size(vectors, 2) == k || return false
    sector_dim = get(payload, "sector_dim", nothing)
    sector_dim isa Integer && sector_dim > 0 && size(vectors, 1) == sector_dim || return false
    get(payload, "scalar_type", nothing) == string(eltype(vectors)) || return false

    ed_seconds = get(payload, "ed_seconds", nothing)
    ed_seconds isa Real && isfinite(ed_seconds) && ed_seconds >= 0 || return false

    tol = get(requested, "tol", nothing)
    tol isa Real && isfinite(tol) && tol > 0 || return false
    tol_casimir = get(requested, "tol_casimir", tol)
    tol_casimir isa Real && isfinite(tol_casimir) && tol_casimir > 0 || return false
    all(r -> r <= tol, residuals) || return false
    all(r -> r <= tol_casimir, casimir_residuals) || return false
    all(r -> r >= 0, residuals) && all(r -> r >= 0, casimir_residuals) && all(r -> r >= 0, c2_dev) || return false

    orth_tol = get(requested, "orthogonality_tol", max(tol, 100eps(Float64) * max(1, nev)))
    orth_tol isa Real && isfinite(orth_tol) && orth_tol > 0 || return false
    for j in axes(vectors, 2)
        abs(norm(view(vectors, :, j)) - 1) <= orth_tol || return false
    end
    gram_defect = norm(vectors' * vectors - I, Inf)
    isfinite(gram_defect) && gram_defect <= orth_tol || return false

    get(manifest, "status", nothing) == "SUCCESS" || return false
    _status_is(get(manifest, "solver_status", nothing), "converged") || return false
    _status_is(get(manifest, "representation_status", nothing), "verified") || return false
    _status_is(get(manifest, "window_status", nothing), "complete") || return false
    _status_is(get(manifest, "window_evidence_grade", nothing), "exhaustive_full_space") || return false
    get(manifest, "window_complete", nothing) === true || return false
    return true
end

"""
    verify_checkpoint_integrity(loaded, requested; strict=true)

Verify a schema-v3 result record after the caller has checked the payload SHA256.
Old, failed, partial, non-finite, or identity-mismatched checkpoints are rejected.
`loaded` is expected to contain `manifest`, `payload`, and `payload_verified=true`.
"""
function verify_checkpoint_integrity(loaded::AbstractDict, requested::AbstractDict; strict::Bool=true)
    get(loaded, "payload_verified", false) === true || return false
    manifest = get(loaded, "manifest", nothing)
    payload = get(loaded, "payload", nothing)
    manifest isa AbstractDict && payload isa AbstractDict || return false
    get(manifest, "schema_version", nothing) == CHECKPOINT_SCHEMA_VERSION || return false
    stored_request = get(manifest, "request", nothing)
    stored_request isa AbstractDict || return false
    if strict && Set(keys(stored_request)) != Set(keys(requested))
        return false
    end
    for (key, request_value) in pairs(requested)
        haskey(stored_request, key) || return false
        isequal(stored_request[key], request_value) || return false
    end
    expected_fingerprint = compute_fingerprint(requested)
    get(manifest, "request_fingerprint", nothing) == expected_fingerprint || return false
    compute_fingerprint(stored_request) == expected_fingerprint || return false
    expected_hash = get(manifest, "payload_sha256", nothing)
    get(loaded, "verified_payload_sha256", nothing) == expected_hash || return false
    payload_file = get(manifest, "payload_file", nothing)
    payload_bytes = get(manifest, "payload_bytes", nothing)
    payload_file isa AbstractString && !isempty(payload_file) || return false
    payload_bytes isa Integer && payload_bytes > 0 || return false
    get(loaded, "verified_payload_bytes", nothing) == payload_bytes || return false
    return _valid_result_payload(manifest, payload, requested)
end

end # module StrictRegressionOracle
