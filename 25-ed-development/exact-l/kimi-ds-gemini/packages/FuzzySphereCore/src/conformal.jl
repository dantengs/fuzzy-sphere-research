"""Fit linear coefficients by column-scaled SVD; keep all complex constraints.

For real physical coefficients, stack real and imaginary equations rather than
discard imaginary parts. `weights` are explicit nonnegative equation weights.
"""
function fit_coefficients(A, b; weights=ones(length(b)), real_coefficients=true,
                          rtol=1e-12)
    size(A, 1) == length(b) == length(weights) || throw(DimensionMismatch("fit rows"))
    all(w -> isfinite(w) && w >= 0, weights) || throw(ArgumentError("invalid weights"))
    rtol = _validate_solver_tolerance("rtol", rtol; allow_zero=true)
    M, y = sqrt.(weights) .* A, sqrt.(weights) .* b
    if real_coefficients
        M, y = vcat(real.(M), imag.(M)), vcat(real.(y), imag.(y))
    end
    scales = [max(norm(c), eps(Float64)) for c in eachcol(M)]
    F = svd(M ./ scales')
    cutoff = isempty(F.S) ? 0.0 : rtol * maximum(F.S)
    keep = F.S .> cutoff
    coefficients = (F.V[:, keep] * ((F.U[:, keep]' * y) ./ F.S[keep])) ./ scales
    (coefficients=coefficients, residual=A * coefficients - b,
     rank=count(keep), singular_values=F.S)
end

"""Strict energy lowering in target×source convention (energies use the same zero)."""
function lowering_matrix(transition, target_energies, source_energies; atol=1e-10)
    size(transition) == (length(target_energies), length(source_energies)) ||
        throw(DimensionMismatch("transition must be target×source"))
    atol = _validate_solver_tolerance("atol", atol; allow_zero=true)
    transition .* [Et < Es - atol for Et in target_energies, Es in source_energies]
end

"""Σq wq Kq†Kq on the common source space; component/sector weights are mandatory."""
function k2_operator(components; weights)
    !isempty(components) && length(components) == length(weights) ||
        throw(DimensionMismatch("one weight per lowering component is required"))
    all(w -> isfinite(w) && w >= 0, weights) || throw(ArgumentError("invalid K² weights"))
    K2 = sum(w * (K' * K) for (w, K) in zip(weights, components))
    Hermitian((K2 + K2') / 2)
end

"""Select low-K² modes and re-diagonalize H in that subspace.

Residuals are in the supplied source space; they do not measure missing target
sectors or truncation of the source/target energy windows.
"""
function project_small_k(H, K2; threshold)
    size(H) == size(K2) || throw(DimensionMismatch("H and K² source spaces"))
    F = eigen(Hermitian(K2))
    keep = findall(<=(threshold), F.values)
    isempty(keep) && throw(ArgumentError("no K² modes below threshold"))
    Q = F.vectors[:, keep]
    HQ = apply(H, Q)
    D = eigen(Hermitian(Q' * HQ))
    V = Q * D.vectors
    residuals = [norm(HQ * D.vectors[:, j] - D.values[j] * V[:, j])
                 for j in eachindex(D.values)]
    discarded = length(keep) < length(F.values) ? F.values[length(keep) + 1] : nothing
    normalized = [residuals[j] / max(norm(HQ * D.vectors[:, j]), abs(D.values[j]), 1)
                  for j in eachindex(D.values)]
    states = StateSet(D.values, V, normalized,
                      (method=:small_k_projection, absolute_residuals=residuals))
    (states=states, k2_eigenvalues=F.values,
     kept_max=maximum(F.values[keep]), discarded_min=discarded,
     gap=isnothing(discarded) ? nothing : discarded - maximum(F.values[keep]))
end

function _lift_matrix_columns(U, V::AbstractMatrix)
    size(U, 2) == size(V, 1) || throw(DimensionMismatch("isometry/state column dimension"))
    T = promote_type(eltype(U), eltype(V))
    lifted = Matrix{T}(undef, size(U, 1), size(V, 2))
    if eltype(U) <: Real && eltype(V) <: Complex
        R = typeof(real(zero(T)))
        source_real = zeros(R, size(V, 1))
        source_imag = similar(source_real)
        target_real = zeros(R, size(U, 1))
        target_imag = similar(target_real)
        for j in axes(V, 2)
            for i in axes(V, 1)
                source_real[i] = real(V[i, j])
                source_imag[i] = imag(V[i, j])
            end
            mul!(target_real, U, source_real)
            mul!(target_imag, U, source_imag)
            for i in axes(lifted, 1)
                lifted[i, j] = complex(target_real[i], target_imag[i])
            end
        end
        scratch_bytes = Int128(length(source_real) + length(source_imag) +
                               length(target_real) + length(target_imag)) * sizeof(Float64)
    else
        for j in axes(V, 2)
            mul!(view(lifted, :, j), U, view(V, :, j))
        end
        scratch_bytes = Int128(0)
    end
    return lifted, scratch_bytes
end

"""Target-tiled matrix elements for an isometry-wrapped operator.

For `A = U_target' * O * U_source`, lift only the supplied Ritz-state blocks
(`U_source * source.V` and `U_target * target.V`) and delegate to the strict
selected-target-row contraction for `O`. This does not materialize `O` or its
full action output. The lifted state blocks are explicit resident inputs and
are included in the delegated contraction's input-storage telemetry. If `O`
does not implement the row-tile protocol, the delegated call fails closed.
"""
function matrix_elements(A::IsometryAction, source, target; kwargs...)
    hasproperty(source, :V) || throw(ArgumentError("source states must expose a V matrix"))
    hasproperty(target, :V) || throw(ArgumentError("target states must expose a V matrix"))
    Vs = source.V
    Vt = target.V
    size(Vs, 1) == size(A, 2) ||
        throw(DimensionMismatch("source state dimension does not match IsometryAction"))
    size(Vt, 1) == size(A, 1) ||
        throw(DimensionMismatch("target state dimension does not match IsometryAction"))

    source_lifted, source_lift_scratch_bytes = _lift_matrix_columns(A.source, Vs)
    target_lifted, target_lift_scratch_bytes = _lift_matrix_columns(A.target, Vt)
    size(source_lifted) == (size(A.source, 1), size(Vs, 2)) ||
        throw(DimensionMismatch("source isometry lift returned an unexpected shape"))
    size(target_lifted) == (size(A.target, 1), size(Vt, 2)) ||
        throw(DimensionMismatch("target isometry lift returned an unexpected shape"))
    all(isfinite, source_lifted) || throw(ArgumentError("source isometry lift contains non-finite values"))
    all(isfinite, target_lifted) || throw(ArgumentError("target isometry lift contains non-finite values"))

    @info "IsometryAction row-tiled matrix elements" operator_type=string(typeof(A.operator)) source_lift_bytes=Base.summarysize(source_lifted) target_lift_bytes=Base.summarysize(target_lifted) source_lift_scratch_bytes=source_lift_scratch_bytes target_lift_scratch_bytes=target_lift_scratch_bytes source_state_count=size(source_lifted, 2) target_state_count=size(target_lifted, 2)
    return matrix_elements(A.operator, (V=source_lifted,), (V=target_lifted,); kwargs...)
end

function matrix_elements(A::Adjoint{<:Any,<:IsometryAction}, source, target; kwargs...)
    return adjoint(matrix_elements(parent(A), target, source; kwargs...))
end
