"""Fit linear coefficients by column-scaled SVD; keep all complex constraints.

For real physical coefficients, stack real and imaginary equations rather than
discard imaginary parts. `weights` are explicit nonnegative equation weights.
"""
function fit_coefficients(A, b; weights=ones(length(b)), real_coefficients=true,
                          rtol=1e-12)
    size(A, 1) == length(b) == length(weights) || throw(DimensionMismatch("fit rows"))
    all(w -> isfinite(w) && w >= 0, weights) || throw(ArgumentError("invalid weights"))
    rtol >= 0 || throw(ArgumentError("negative rank tolerance"))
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
    atol >= 0 || throw(ArgumentError("negative energy tolerance"))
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
    residuals=zeros(length(D.values));normalized=similar(residuals)
    work=Vector{promote_type(eltype(HQ),eltype(D.vectors))}(undef,size(HQ,1))
    for j in eachindex(D.values)
        mul!(work,HQ,view(D.vectors,:,j))
        scale=max(norm(work),abs(D.values[j]),1)
        work .-= D.values[j].*view(V,:,j)
        residuals[j]=norm(work);normalized[j]=residuals[j]/scale
    end
    discarded = length(keep) < length(F.values) ? F.values[length(keep) + 1] : nothing
    states = StateSet(D.values, V, normalized,
                      (method=:small_k_projection, absolute_residuals=residuals))
    (states=states, k2_eigenvalues=F.values,
     kept_max=maximum(F.values[keep]), discarded_min=discarded,
     gap=isnothing(discarded) ? nothing : discarded - maximum(F.values[keep]))
end
