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

# Type declaration precedes the tile-contraction methods below; the action
# implementation itself is kept with its row-partitioned kernels further down.
struct RowSparseAction{T} <: AbstractMatrix{T}
    transposed::SparseMatrixCSC{T,Int}
    ranges::Vector{UnitRange{Int}}
    parallel::Bool
end

const MATRIX_ELEMENT_TILE_BUDGET_BYTES = 64 * 1024^2

# Extension protocol for custom actions: a specialization returning true must
# be paired with `_matrix_elements_tile_block(::CustomAction, rows)`, whose
# result represents exactly those target rows. Do not claim support when the
# only available operation produces all target rows; no full-output fallback is
# provided by `matrix_elements`.
"""Whether an operator implements the selected-target-row action protocol."""
_matrix_elements_has_row_tiles(::Any) = false
_matrix_elements_has_row_tiles(::StridedMatrix) = true
_matrix_elements_has_row_tiles(::SparseMatrixCSC) = true
_matrix_elements_has_row_tiles(::Adjoint{<:Any,<:StridedMatrix}) = true
_matrix_elements_has_row_tiles(::Transpose{<:Any,<:StridedMatrix}) = true
_matrix_elements_has_row_tiles(::Adjoint{<:Any,<:SparseMatrixCSC}) = true
_matrix_elements_has_row_tiles(::Transpose{<:Any,<:SparseMatrixCSC}) = true
_matrix_elements_has_row_tiles(::RowSparseAction) = true
_matrix_elements_has_row_tiles(A::AffineAction) = all(_matrix_elements_has_row_tiles, A.terms)

_matrix_elements_tile_block(O::StridedMatrix, rows) = view(O, rows, :)
_matrix_elements_tile_block(O::Adjoint{<:Any,<:StridedMatrix}, rows) = view(O, rows, :)
_matrix_elements_tile_block(O::Transpose{<:Any,<:StridedMatrix}, rows) = view(O, rows, :)
_matrix_elements_tile_block(O::SparseMatrixCSC, rows) = O[rows, :]
_matrix_elements_tile_block(O::Adjoint{<:Any,<:SparseMatrixCSC}, rows) = O[rows, :]
_matrix_elements_tile_block(O::Transpose{<:Any,<:SparseMatrixCSC}, rows) = O[rows, :]

function _matrix_elements_tile_block(O::RowSparseAction, rows)
    # `transposed[:, rows]` is exactly the CSC columns for these output rows;
    # the non-conjugating transpose restores target-by-source orientation.
    return transpose(O.transposed[:, rows])
end

function _matrix_elements_prepare_tile(O, rows)
    _matrix_elements_tile_block(O, rows)
end

function _matrix_elements_prepare_tile(O::AffineAction, rows)
    coefficients = Any[]
    blocks = Any[]
    for (coefficient, term) in zip(O.coefficients, O.terms)
        iszero(coefficient) && continue
        push!(coefficients, coefficient)
        push!(blocks, _matrix_elements_prepare_tile(term, rows))
    end
    return (;coefficients, blocks)
end

_matrix_elements_tile_storage_bytes(tile::SparseMatrixCSC) = Int128(Base.summarysize(tile))
_matrix_elements_tile_storage_bytes(tile::Adjoint{<:Any,<:SparseMatrixCSC}) = Int128(Base.summarysize(parent(tile)))
_matrix_elements_tile_storage_bytes(tile::Transpose{<:Any,<:SparseMatrixCSC}) = Int128(Base.summarysize(parent(tile)))
_matrix_elements_tile_storage_bytes(tile::AbstractMatrix) = Int128(0)
function _matrix_elements_tile_storage_bytes(tile::NamedTuple{(:coefficients,:blocks)})
    sum(_matrix_elements_tile_storage_bytes(block) for block in tile.blocks; init=Int128(0))
end

function _matrix_elements_apply_tile!(Y::AbstractMatrix, tile::AbstractMatrix,
                                       X::AbstractMatrix)
    mul!(Y, tile, X)
    return Y
end

function _matrix_elements_apply_tile!(Y::AbstractMatrix, tile::NamedTuple{(:coefficients,:blocks)},
                                       X::AbstractMatrix)
    fill!(Y, zero(eltype(Y)))
    scratch = similar(Y)
    for (coefficient, block) in zip(tile.coefficients, tile.blocks)
        mul!(scratch, block, X)
        axpy!(coefficient, scratch, Y)
    end
    return Y
end

function _matrix_elements_row_counts(O::SparseMatrixCSC)
    counts = zeros(Int, size(O, 1))
    @inbounds for row in rowvals(O)
        counts[row] += 1
    end
    return counts
end
_matrix_elements_row_counts(O::Adjoint{<:Any,<:SparseMatrixCSC}) = diff(parent(O).colptr)
_matrix_elements_row_counts(O::Transpose{<:Any,<:SparseMatrixCSC}) = diff(parent(O).colptr)
_matrix_elements_row_counts(O::RowSparseAction) = diff(O.transposed.colptr)
function _matrix_elements_row_counts(O::AffineAction)
    counts = map(_matrix_elements_row_counts, O.terms)
    isempty(counts) && return nothing
    any(x -> !isnothing(x), counts) || return nothing
    total = zeros(Int, size(O, 1))
    for rows in counts
        rows === nothing || (total .+= rows)
    end
    return total
end
_matrix_elements_row_counts(::Any) = nothing

function _matrix_elements_operator_fixed_bytes(O::SparseMatrixCSC, rows)
    2 * Int128(size(O, 2) + 1) * sizeof(Int)
end
function _matrix_elements_operator_fixed_bytes(O::Adjoint{<:Any,<:SparseMatrixCSC}, rows)
    2 * Int128(size(O, 2) + 1) * sizeof(Int)
end
function _matrix_elements_operator_fixed_bytes(O::Transpose{<:Any,<:SparseMatrixCSC}, rows)
    2 * Int128(size(O, 2) + 1) * sizeof(Int)
end
function _matrix_elements_operator_fixed_bytes(O::RowSparseAction, rows)
    2 * Int128(length(rows) + 1) * sizeof(Int)
end
function _matrix_elements_operator_fixed_bytes(O::AffineAction, rows)
    sum(_matrix_elements_operator_fixed_bytes(term, rows) for term in O.terms; init=Int128(0))
end
_matrix_elements_operator_fixed_bytes(::Any, rows) = Int128(0)

function _matrix_elements_tile_working_bytes(O, rows::UnitRange{Int}, rhs_count::Int,
        scalar_bytes::Int, row_counts)
    output_bytes = Int128(length(rows)) * rhs_count * scalar_bytes
    row_count_bytes = row_counts === nothing ? Int128(0) :
        Int128(length(row_counts)) * sizeof(Int)
    if O isa SparseMatrixCSC || O isa Adjoint{<:Any,<:SparseMatrixCSC} ||
       O isa Transpose{<:Any,<:SparseMatrixCSC} || O isa RowSparseAction
        nnz_tile = sum(@view(row_counts[rows]); init=0)
        operator_bytes = _matrix_elements_operator_fixed_bytes(O, rows) +
            2 * Int128(nnz_tile) * Int128(sizeof(Int) + sizeof(eltype(O)))
        return output_bytes + operator_bytes + row_count_bytes
    elseif O isa AffineAction
        nnz_tile = row_counts === nothing ? 0 : sum(@view(row_counts[rows]); init=0)
        operator_bytes = _matrix_elements_operator_fixed_bytes(O, rows) +
            2 * Int128(nnz_tile) * Int128(sizeof(Int) + sizeof(eltype(O)))
        # One tile-sized action buffer is live while affine terms are applied.
        return 2 * output_bytes + operator_bytes + row_count_bytes
    end
    return output_bytes + row_count_bytes
end

function _matrix_elements_row_tiles(O, target_dim::Int, rhs_requested::Int,
        scalar_bytes::Int, requested_rows::Int, budget_bytes::Int)
    row_counts = _matrix_elements_row_counts(O)
    rhs_count = rhs_requested
    while rhs_count >= 1
        tiles = UnitRange{Int}[]
        first_row = 1
        valid = true
        while first_row <= target_dim
            last_row = min(target_dim, first_row + requested_rows - 1)
            while last_row >= first_row
                rows = first_row:last_row
                workspace = _matrix_elements_tile_working_bytes(O, rows,
                    rhs_count, scalar_bytes, row_counts)
                workspace <= budget_bytes && break
                last_row -= 1
            end
            if last_row < first_row
                valid = false
                break
            end
            push!(tiles, first_row:last_row)
            first_row = last_row + 1
        end
        valid && return tiles, rhs_count, row_counts
        rhs_count == 1 && break
        rhs_count = max(1, div(rhs_count, 2))
    end
    throw(ArgumentError("one target row and one RHS exceed the $(budget_bytes)-byte matrix-element tile budget"))
end

"""Target-by-source matrix elements, accumulated by target rows and source RHS batches.

For dense/sparse matrices, row-sparse actions, and affine combinations of those
operators, only `O[target_rows,:] * source.V[:,rhs]` is materialized. The final
small matrix is accumulated tile by tile, retaining complex conjugation and all
cross-column entries. `tile_budget_bytes` bounds explicit target/action tile
storage; `source.V`, `target.V`, the operator and the result remain caller-owned.
The access-byte fields in the log are logical view-scan estimates, not disk-I/O
measurements; this method does not create an out-of-core store.
Custom actions opt in by specializing `_matrix_elements_has_row_tiles(::T)`
and `_matrix_elements_tile_block(::T, rows)`. The first may return true only
when the second returns an action for those target rows alone. Operators
without that selected-row action fail closed; there is no full-output fallback.
"""
function matrix_elements(O, source, target;
        target_tile_rows::Int=256, rhs_block::Int=64,
        tile_budget_bytes::Int=MATRIX_ELEMENT_TILE_BUDGET_BYTES)
    target_tile_rows >= 1 || throw(ArgumentError("target_tile_rows must be positive"))
    rhs_block >= 1 || throw(ArgumentError("rhs_block must be positive"))
    tile_budget_bytes >= 1 || throw(ArgumentError("tile_budget_bytes must be positive"))
    Vs=source.V
    Vt=target.V
    size(O,2)==size(Vs,1) || throw(DimensionMismatch("operator source dimension does not match source.V"))
    size(O,1)==size(Vt,1) || throw(DimensionMismatch("operator target dimension does not match target.V"))
    T=promote_type(eltype(O),eltype(Vs),eltype(Vt))
    M=zeros(T,size(Vt,2),size(Vs,2))
    (size(Vt,2)==0 || size(Vs,2)==0 || size(O,1)==0) && return M
    _matrix_elements_has_row_tiles(O) || throw(ArgumentError(
        "operator $(typeof(O)) has no target-row tile action; implement a row-tiled " *
        "action before using matrix_elements (full-output fallbacks are disabled)"))

    rhs_requested=min(rhs_block,size(Vs,2))
    tiles,rhs_count,row_counts=_matrix_elements_row_tiles(O,size(O,1),
        rhs_requested,sizeof(T),target_tile_rows,tile_budget_bytes)
    max_tile_rows=maximum(length,tiles;init=0)
    Z=Matrix{T}(undef,max_tile_rows,rhs_count)
    input_bytes=Int128(Base.summarysize(Vs))+Int128(Base.summarysize(Vt))
    result_bytes=Int128(sizeof(T))*Int128(length(M))
    operator_bytes=Int128(Base.summarysize(O))
    source_logical_bytes=Int128(length(Vs))*sizeof(eltype(Vs))
    target_logical_bytes=Int128(length(Vt))*sizeof(eltype(Vt))
    source_access_bytes=source_logical_bytes*length(tiles)
    rhs_batches=cld(size(Vs,2),rhs_count)
    target_access_bytes=target_logical_bytes*rhs_batches
    @info "Target-tiled matrix-element contraction" operator_type=string(typeof(O)) target_tile_count=length(tiles) max_target_tile_rows=max_tile_rows rhs_block=rhs_count tile_budget_bytes input_isometry_bytes=input_bytes operator_bytes result_bytes source_access_bytes target_access_bytes source_access_pass_count=length(tiles) target_access_pass_count=rhs_batches source_access_is_target_tile_batched_views=true source_access_semantics="logical view-scan estimate; no out-of-core store"

    tile_storage_max=Int128(0)
    tile_storage_total=Int128(0)
    for rows in tiles
        tile_operator=_matrix_elements_prepare_tile(O,rows)
        tile_storage_bytes=_matrix_elements_tile_storage_bytes(tile_operator)
        tile_storage_max=max(tile_storage_max,tile_storage_bytes)
        tile_storage_total+=tile_storage_bytes
        Ztile=view(Z,1:length(rows),:)
        Wt_tile=view(Vt,rows,:)
        for first_rhs in 1:rhs_count:size(Vs,2)
            last_rhs=min(size(Vs,2),first_rhs+rhs_count-1)
            rhs_rows=first_rhs:last_rhs
            Xb=view(Vs,:,rhs_rows)
            Zc=view(Ztile,:,1:length(rhs_rows))
            _matrix_elements_apply_tile!(Zc,tile_operator,Xb)
            mul!(view(M,:,rhs_rows),adjoint(Wt_tile),Zc,one(T),one(T))
        end
    end
    @info "Target-tiled matrix-element contraction complete" tile_operator_storage_peak_bytes=tile_storage_max tile_operator_storage_total_bytes=tile_storage_total target_tile_count=length(tiles) source_pass_count=length(tiles) target_pass_count=rhs_batches
    return M
end

"""CSR action with one writer per output row and nnz-balanced task partitions.

Construction transposes CSC storage once. No per-thread full-size output buffers.
Choose parallel=false when an outer task pool already owns the Julia threads.
"""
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

const SparseHamiltonian = RowSparseAction
export SparseHamiltonian
