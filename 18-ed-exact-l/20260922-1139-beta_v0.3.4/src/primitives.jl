"""Converged physical eigenpairs; info states how window completeness was assessed."""
struct StateSet{T,I}
    E::Vector{Float64}
    V::Matrix{T}
    residuals::Vector{Float64}
    info::I
end
StateSet(E,V,residuals; info=(method=:unspecified,),copy_vectors=true) =
    StateSet(Float64.(E),copy_vectors ? Matrix(V) : convert(Matrix{eltype(V)},V),Float64.(residuals),info)


"""Batched action also works for rectangular and matrix-free operators."""
function apply(H, X::AbstractMatrix)
    Y = Matrix{promote_type(eltype(H),eltype(X))}(undef, size(H,1), size(X,2))
    apply!(Y,H,X)
end
apply(H, x::AbstractVector) = vec(apply(H, reshape(x,:,1)))

"""Apply a block of vectors into caller-owned storage; specialized actions share data."""
function apply!(Y::AbstractMatrix,H,X::AbstractMatrix)
    if eltype(H)<:Real && eltype(X)<:Complex
        T=promote_type(eltype(H),typeof(real(zero(eltype(X)))))
        xr=Vector{T}(undef,size(X,1));xi=similar(xr)
        work=Vector{T}(undef,size(Y,1))
        for j in axes(X,2)
            x=view(X,:,j);y=view(Y,:,j)
            xr .= real.(x);xi .= imag.(x)
            mul!(work,H,xr);y .= work
            mul!(work,H,xi);y .+= im.*work
        end
        return Y
    end
    for j in axes(X,2)
        mul!(view(Y,:,j),H,view(X,:,j))
    end
    Y
end
apply!(Y::AbstractMatrix,H::StridedMatrix,X::AbstractMatrix)=mul!(Y,H,X)

"""Target-by-source matrix elements. Eigensystems are supplied, never re-solved."""
function matrix_elements(O,source,target;blocksize=8)
    T=promote_type(eltype(O),eltype(source.V))
    M=Matrix{promote_type(T,eltype(target.V))}(undef,size(target.V,2),size(source.V,2))
    work=Matrix{T}(undef,size(O,1),min(blocksize,size(source.V,2)))
    for first in 1:blocksize:size(source.V,2)
        last=min(first+blocksize-1,size(source.V,2));ids=first:last
        W=view(work,:,1:length(ids))
        apply!(W,O,view(source.V,:,ids))
        mul!(view(M,:,ids),adjoint(target.V),W)
    end
    M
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
