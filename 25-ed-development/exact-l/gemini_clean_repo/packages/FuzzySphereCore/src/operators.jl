"""Fixed-space H(theta) = sum coefficients(theta)[q] * terms[q]."""
struct AffineFamily{T,F}
    terms::T
    coefficients::F
    function AffineFamily(terms, coefficients)
        isempty(terms) && throw(ArgumentError("at least one Hamiltonian term is needed"))
        dims = size(first(terms))
        all(H -> size(H) == dims, terms) || throw(DimensionMismatch("affine terms"))
        new{typeof(terms),typeof(coefficients)}(terms, coefficients)
    end
end

"""Matrices share read-only storage; mutable actions specialize this for task-owned scratch."""
action_workspace(H) = H

struct AffineAction{T,A,C} <: AbstractMatrix{T}
    terms::A
    coefficients::C
    scratch::Vector{T}
end
function at(family::AffineFamily, theta)
    a = family.coefficients(theta)
    length(a) == length(family.terms) || throw(DimensionMismatch("affine coefficients"))
    terms = map(action_workspace, family.terms)
    T = promote_type(map(eltype, terms)..., map(typeof, a)...)
    AffineAction{T,typeof(terms),typeof(a)}(terms, a, zeros(T, size(first(terms), 1)))
end
Base.size(H::AffineAction) = size(first(H.terms))
Base.size(H::AffineAction, d::Int) = size(first(H.terms), d)
function LinearAlgebra.mul!(y::AbstractVector, H::AffineAction, x::AbstractVector)
    fill!(y, zero(eltype(y)))
    T = promote_type(eltype(H),eltype(x))
    scratch = T == eltype(H.scratch) ? H.scratch : Vector{T}(undef,size(H,1))
    for (a, term) in zip(H.coefficients, H.terms)
        iszero(a) && continue
        mul!(scratch, term, x)
        axpy!(a, scratch, y)
    end
    y
end
Base.:*(H::AffineAction, x::AbstractVector) = mul!(zeros(promote_type(eltype(H),eltype(x)),size(H,1)),H,x)
function action_workspace(H::AffineAction{T}) where T
    terms=map(action_workspace,H.terms)
    coefficients=map(identity,H.coefficients)
    AffineAction{T,typeof(terms),typeof(coefficients)}(terms,coefficients,similar(H.scratch))
end

"""Batched action also works for rectangular and matrix-free operators."""
function apply(H, X::AbstractMatrix)
    if eltype(H)<:Real && eltype(X)<:Complex
        # Real specialized kernels can contract complex states by linearity.
        return complex.(apply(H,real.(X)),apply(H,imag.(X)))
    end
    Y = Matrix{promote_type(eltype(H),eltype(X))}(undef, size(H,1), size(X,2))
    apply!(Y,H,X)
end
apply(H, x::AbstractVector) = vec(apply(H, reshape(x,:,1)))

"""Apply a block of vectors into caller-owned storage; specialized actions share data."""
function apply!(Y::AbstractMatrix,H,X::AbstractMatrix)
    if eltype(H)<:Real && eltype(X)<:Complex
        Y .= complex.(apply(H,real.(X)),apply(H,imag.(X)))
        return Y
    end
    for j in axes(X,2)
        mul!(view(Y,:,j),H,view(X,:,j))
    end
    Y
end
apply!(Y::AbstractMatrix,H::StridedMatrix,X::AbstractMatrix)=mul!(Y,H,X)

"""Target-by-source matrix elements. Eigensystems are supplied, never re-solved."""
matrix_elements(O, source, target) = target.V' * apply(O, source.V)

"""CSR action with one writer per output row and nnz-balanced task partitions.

Construction transposes CSC storage once. No per-thread full-size output buffers.
Choose parallel=false when an outer task pool already owns the Julia threads.
"""
struct RowSparseAction{T} <: AbstractMatrix{T}
    transposed::SparseMatrixCSC{T,Int}
    ranges::Vector{UnitRange{Int}}
    parallel::Bool
end
# Default worker cap: measured ED regression beyond ~64 physical cores comes
# from task counts following Threads.nthreads() unbounded (see
# analysis_128_256_regression_20260915.md); extra cores stay idle rather than
# entering the superlinear scheduling region.
function RowSparseAction(A::SparseMatrixCSC; workers=min(Threads.nthreads(),64), parallel=true)
    At = copy(transpose(A)) # transpose, not adjoint: preserve complex entries
    n = size(A,1)
    cuts = [1]
    for k in 1:min(workers,n)-1
        target = 1 + div(k*nnz(A),min(workers,n))
        push!(cuts, clamp(searchsortedfirst(At.colptr,target),last(cuts),n+1))
    end
    push!(cuts,n+1)
    RowSparseAction(At,[cuts[i]:cuts[i+1]-1 for i in 1:length(cuts)-1],parallel)
end
Base.size(A::RowSparseAction) = reverse(size(A.transposed))
Base.size(A::RowSparseAction,d::Int) = d <= 2 ? size(A)[d] : 1
function _rowmul!(y,A,x,rows)
    t = A.transposed
    @inbounds for i in rows
        acc = zero(eltype(y))
        for k in t.colptr[i]:t.colptr[i+1]-1
            acc += t.nzval[k]*x[t.rowval[k]]
        end
        y[i] = acc
    end
end
function LinearAlgebra.mul!(y::AbstractVector,A::RowSparseAction,x::AbstractVector)
    if A.parallel && length(A.ranges)>1
        @sync for rows in A.ranges
            Threads.@spawn _rowmul!(y,A,x,rows)
        end
    else
        for rows in A.ranges
            _rowmul!(y,A,x,rows)
        end
    end
    y
end

# One row owner traverses sparse coefficients for all RHS columns. No copy of
# the sparse operator, full output, or Krylov space is made for a worker.
function _rowblock_add!(Y,A,X,rows,a)
    t=A.transposed
    @inbounds for i in rows
        for k in t.colptr[i]:t.colptr[i+1]-1
            value=a*t.nzval[k]; column=t.rowval[k]
            for j in axes(X,2)
                Y[i,j]+=value*X[column,j]
            end
        end
    end
end

function apply!(Y::AbstractMatrix,A::RowSparseAction,X::AbstractMatrix)
    function rows!(rows)
        @inbounds for j in axes(Y,2), i in rows; Y[i,j]=zero(eltype(Y)); end
        _rowblock_add!(Y,A,X,rows,one(eltype(A)))
    end
    if A.parallel && length(A.ranges)>1
        @sync for rows in A.ranges; Threads.@spawn rows!(rows); end
    else
        for rows in A.ranges; rows!(rows); end
    end
    Y
end

function apply!(Y::AbstractMatrix,H::AffineAction,X::AbstractMatrix)
    if eltype(H)<:Real && eltype(X)<:Complex && !all(t->t isa RowSparseAction,H.terms)
        Y .= complex.(apply(H,real.(X)),apply(H,imag.(X)))
        return Y
    end
    if all(t->t isa RowSparseAction,H.terms)
        A=first(H.terms)
        function rows!(rows)
            @inbounds for j in axes(Y,2), i in rows; Y[i,j]=zero(eltype(Y)); end
            for (a,t) in zip(H.coefficients,H.terms)
                iszero(a) || _rowblock_add!(Y,t,X,rows,a)
            end
        end
        if A.parallel && length(A.ranges)>1
            @sync for rows in A.ranges; Threads.@spawn rows!(rows); end
        else
            for rows in A.ranges; rows!(rows); end
        end
        return Y
    end
    for j in axes(X,2); mul!(view(Y,:,j),H,view(X,:,j)); end
    Y
end



"""
    PenaltyAction(H, C2; target_casimir=0.0, mu=2.0)

Linear action representing the shifted Hamiltonian:
    H_eff = H + mu * (C2 - target_casimir * I)^2

Designed to shift unwanted Casimir sectors upward in energy by at least mu * gap^2,
leaving the target Casimir eigenspace strictly untouched with zero distortion.
Avoids explicit assembly of (C2 - c*I)^2 and avoids Chebyshev subspace projection.
"""
struct PenaltyAction{T,TH,TC} <: AbstractMatrix{T}
    H::TH
    C2::TC
    target_casimir::Float64
    mu::Float64
    scratch1::Vector{T}
    scratch2::Vector{T}
    scratch3::Vector{T}
end

function PenaltyAction(H, C2; target_casimir::Real=0.0, mu::Real=2.0)
    n = size(H, 1)
    (size(H, 2) == n && size(C2) == (n, n)) || throw(DimensionMismatch("H and C2 dimensions must match"))
    T = promote_type(eltype(H), eltype(C2), Float64)
    PenaltyAction{T,typeof(H),typeof(C2)}(
        H, C2, Float64(target_casimir), Float64(mu),
        zeros(T, n), zeros(T, n), zeros(T, n)
    )
end

Base.size(P::PenaltyAction) = size(P.H)
Base.size(P::PenaltyAction, d::Int) = size(P.H, d)
Base.eltype(P::PenaltyAction{T}) where {T} = T

action_workspace(P::PenaltyAction) = PenaltyAction(
    action_workspace(P.H), action_workspace(P.C2);
    target_casimir=P.target_casimir, mu=P.mu
)

function LinearAlgebra.mul!(y::AbstractVector, P::PenaltyAction, x::AbstractVector)
    # y = H * x
    mul!(y, P.H, x)
    if iszero(P.mu)
        return y
    end
    # scratch1 = (C2 - c*I) * x = C2 * x - c * x
    mul!(P.scratch1, P.C2, x)
    if !iszero(P.target_casimir)
        LinearAlgebra.axpy!(-P.target_casimir, x, P.scratch1)
    end
    # scratch2 = (C2 - c*I) * scratch1 = C2 * scratch1 - c * scratch1
    mul!(P.scratch2, P.C2, P.scratch1)
    if !iszero(P.target_casimir)
        LinearAlgebra.axpy!(-P.target_casimir, P.scratch1, P.scratch2)
    end
    # y = y + mu * scratch2
    LinearAlgebra.axpy!(P.mu, P.scratch2, y)
    return y
end
