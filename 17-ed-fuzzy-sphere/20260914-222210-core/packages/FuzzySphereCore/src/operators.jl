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
    for j in axes(X,2)
        mul!(view(Y,:,j), H, view(X,:,j))
    end
    Y
end
apply(H, x::AbstractVector) = vec(apply(H, reshape(x,:,1)))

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
function RowSparseAction(A::SparseMatrixCSC; workers=Threads.nthreads(), parallel=true)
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
