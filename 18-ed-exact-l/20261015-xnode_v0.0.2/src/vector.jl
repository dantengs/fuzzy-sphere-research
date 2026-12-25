# Local storage plus the VectorInterface contract used by unmodified KrylovKit.
import LinearAlgebra
import VectorInterface

abstract type AbstractTransport end

"""Single-rank transport; importing MPI is unnecessary for local validation."""
struct SerialTransport <: AbstractTransport end
transport_rank(::SerialTransport) = 0
transport_size(::SerialTransport) = 1
allreduce_sum(::SerialTransport, value::Number) = value
allreduce_max(::SerialTransport, value::Real) = value
_assert_collective_thread(::AbstractTransport) = nothing
_validate_transport_context(::AbstractTransport, context) = nothing

"""
    DistContext(transport, counts; max_workspace_bytes=1024^3)

Rank ownership in packed-by-rank order. `counts[r+1]` is the number of local
entries on zero-based rank `r`. Counts and displacements are immutable and
limited to Int32 for the MPI VBuffer interface. Construct once and share the
same context among every vector in one Krylov solve. Separate contexts are
deliberately incompatible, even when their counts happen to match.

The workspace limit applies to each explicitly allocated gather buffer; a
caller owning multiple full buffers must also budget their combined size.
"""
struct DistContext{T<:AbstractTransport,N}
    transport::T
    counts::NTuple{N,Int32}
    displacements::NTuple{N,Int32}
    rank::Int
    global_length::Int
    max_workspace_bytes::Int
    identity::Base.RefValue{Nothing}
end

function DistContext(transport::AbstractTransport, counts;
                     max_workspace_bytes::Integer=1024^3)
    _assert_collective_thread(transport)
    n = transport_size(transport)
    r = transport_rank(transport)
    n > 0 || throw(ArgumentError("transport must contain at least one rank"))
    0 <= r < n || throw(ArgumentError("transport rank is out of range"))
    length(counts) == n || throw(DimensionMismatch("one count per transport rank is required"))
    0 <= max_workspace_bytes <= typemax(Int) || throw(ArgumentError("invalid workspace memory budget"))
    counts32 = Int32[]
    displacements32 = Int32[]
    total = 0
    for count in counts
        count isa Integer || throw(ArgumentError("rank counts must be integers"))
        0 <= count <= typemax(Int32) || throw(ArgumentError("rank count exceeds the Int32 MPI limit"))
        push!(displacements32, Int32(total))
        total = Base.checked_add(total, Int(count))
        total <= typemax(Int32) || throw(ArgumentError("packed vector exceeds the Int32 MPI displacement limit"))
        push!(counts32, Int32(count))
    end
    context = DistContext(transport, Tuple(counts32), Tuple(displacements32),
                          r, total, Int(max_workspace_bytes), Ref(nothing))
    _validate_transport_context(transport, context)
    return context
end

local_length(context::DistContext) = Int(context.counts[context.rank + 1])
global_length(context::DistContext) = context.global_length

"""A Krylov vector containing exactly this rank's owned entries, in owner order."""
struct DistVector{T<:Number,C<:DistContext}
    data::Vector{T}
    context::C
    function DistVector(data::Vector{T}, context::C) where {T<:Number,C<:DistContext}
        length(data) == local_length(context) || throw(DimensionMismatch("local vector length differs from rank ownership"))
        return new{T,C}(data, context)
    end
end

local_length(x::DistVector) = local_length(x.context)
global_length(x::DistVector) = global_length(x.context)
Base.eltype(::Type{<:DistVector{T}}) where {T} = T
Base.eltype(x::DistVector) = eltype(typeof(x))
Base.copy(x::DistVector) = DistVector(copy(x.data), x.context)
# Deep-copying a Krylov factorization must preserve communicator/layout identity.
function Base.deepcopy_internal(x::DistVector, dict::IdDict)
    haskey(dict, x) && return dict[x]
    y = DistVector(Base.deepcopy_internal(x.data, dict), x.context)
    dict[x] = y
    return y
end

function _check_local_length(x::DistVector)
    length(x.data) == local_length(x) || throw(DimensionMismatch("local storage was resized after construction"))
    return nothing
end
function _check_compatible(x::DistVector, y::DistVector)
    x.context.identity === y.context.identity || throw(ArgumentError("distributed vector layout/context identity mismatch"))
    _check_local_length(x)
    _check_local_length(y)
    return nothing
end

VectorInterface.scalartype(::Type{<:DistVector{T}}) where {T} = T
VectorInterface.zerovector(x::DistVector, ::Type{S}) where {S<:Number} =
    DistVector(zeros(S, local_length(x)), x.context)
function VectorInterface.zerovector!(x::DistVector)
    _check_local_length(x)
    VectorInterface.zerovector!(x.data)
    return x
end
VectorInterface.zerovector!!(x::DistVector) = VectorInterface.zerovector!(x)
VectorInterface.scale(x::DistVector, a::Number) =
    DistVector(VectorInterface.scale(x.data, a), x.context)
function VectorInterface.scale!(x::DistVector, a::Number)
    _check_local_length(x)
    VectorInterface.scale!(x.data, a)
    return x
end
function VectorInterface.scale!!(x::DistVector, a::Number)
    _check_local_length(x)
    data = VectorInterface.scale!!(x.data, a)
    return data === x.data ? x : DistVector(data, x.context)
end
function VectorInterface.scale!(y::DistVector, x::DistVector, a::Number)
    _check_compatible(y, x)
    VectorInterface.scale!(y.data, x.data, a)
    return y
end
function VectorInterface.scale!!(y::DistVector, x::DistVector, a::Number)
    _check_compatible(y, x)
    data = VectorInterface.scale!!(y.data, x.data, a)
    return data === y.data ? y : DistVector(data, y.context)
end
function VectorInterface.add(y::DistVector, x::DistVector, a::Number, b::Number)
    _check_compatible(y, x)
    return DistVector(VectorInterface.add(y.data, x.data, a, b), y.context)
end
function VectorInterface.add!(y::DistVector, x::DistVector, a::Number, b::Number)
    _check_compatible(y, x)
    VectorInterface.add!(y.data, x.data, a, b)
    return y
end
function VectorInterface.add!!(y::DistVector, x::DistVector, a::Number, b::Number)
    _check_compatible(y, x)
    data = VectorInterface.add!!(y.data, x.data, a, b)
    return data === y.data ? y : DistVector(data, y.context)
end

function LinearAlgebra.dot(x::DistVector, y::DistVector)
    _check_compatible(x, y)
    _assert_collective_thread(x.context.transport)
    return allreduce_sum(x.context.transport, LinearAlgebra.dot(x.data, y.data))
end
VectorInterface.inner(x::DistVector, y::DistVector) = LinearAlgebra.dot(x, y)
function LinearAlgebra.norm(x::DistVector)
    _check_local_length(x)
    transport = x.context.transport
    _assert_collective_thread(transport)
    # Scale before squaring, including on empty ranks, to avoid overflow and
    # underflow when a globally normalized Krylov vector has extreme entries.
    scale = allreduce_max(transport, LinearAlgebra.norm(x.data))
    iszero(scale) && return scale
    isfinite(scale) || return scale
    local_sum = sum(value -> abs2(value / scale), x.data;
                    init=zero(typeof(scale)))
    return scale * sqrt(allreduce_sum(transport, local_sum))
end
LinearAlgebra.norm(x::DistVector, p::Real) = p == 2 ? LinearAlgebra.norm(x) :
    throw(ArgumentError("DistVector implements only the global Euclidean norm"))
Base.zero(x::DistVector) = VectorInterface.zerovector(x)
Base.:*(a::Number, x::DistVector) = VectorInterface.scale(x, a)
Base.:*(x::DistVector, a::Number) = VectorInterface.scale(x, a)
Base.:/(x::DistVector, a::Number) = VectorInterface.scale(x, inv(a))
Base.:+(x::DistVector, y::DistVector) = VectorInterface.add(x, y)
Base.:-(x::DistVector, y::DistVector) = VectorInterface.add(x, y, -1)
Base.:-(x::DistVector) = VectorInterface.scale(x, -1)
function Base.copyto!(y::DistVector, x::DistVector)
    _check_compatible(y, x)
    copyto!(y.data, x.data)
    return y
end
LinearAlgebra.rmul!(x::DistVector, a::Number) = VectorInterface.scale!(x, a)
LinearAlgebra.lmul!(a::Number, x::DistVector) = VectorInterface.scale!(x, a)
LinearAlgebra.axpy!(a::Number, x::DistVector, y::DistVector) = VectorInterface.add!(y, x, a)
LinearAlgebra.axpby!(a::Number, x::DistVector, b::Number, y::DistVector) = VectorInterface.add!(y, x, a, b)

"""Required bytes for one full packed input workspace; throws before allocation."""
function packed_workspace_bytes(context::DistContext, ::Type{T}) where {T<:Number}
    isbitstype(T) || throw(ArgumentError("packed gather requires an isbits scalar type"))
    bytes = Base.checked_mul(global_length(context), sizeof(T))
    bytes <= context.max_workspace_bytes || throw(ArgumentError("packed input workspace requires $bytes bytes, exceeding budget $(context.max_workspace_bytes)"))
    return bytes
end
function packed_workspace(context::DistContext, ::Type{T}=Float64) where {T<:Number}
    packed_workspace_bytes(context, T)
    return Vector{T}(undef, global_length(context))
end
packed_workspace(x::DistVector) = packed_workspace(x.context, eltype(x))

"""Gather owned pieces in rank order into an application-owned full input buffer."""
function allgather_packed!(workspace::Vector{T}, x::DistVector{T}) where {T}
    _check_local_length(x)
    length(workspace) == global_length(x) || throw(DimensionMismatch("packed gather workspace has incorrect length"))
    packed_workspace_bytes(x.context, T)
    Base.mightalias(workspace, x.data) && throw(ArgumentError("gather workspace must not alias local vector storage"))
    _assert_collective_thread(x.context.transport)
    _allgather_packed!(x.context.transport, workspace, x.data, x.context)
    return workspace
end
function _allgather_packed!(::SerialTransport, workspace, data, ::DistContext)
    copyto!(workspace, data)
    return workspace
end
