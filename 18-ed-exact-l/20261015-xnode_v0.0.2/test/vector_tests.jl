using Test
using LinearAlgebra
using KrylovKit
import VectorInterface

# Compatible with the integrated suite, or `include("src/XNode.jl"); include(...)`.
const VI = VectorInterface

@testset "DistVector local ownership and VectorInterface" begin
    context = XNode.DistContext(XNode.SerialTransport(), [4])
    x = XNode.DistVector([1.0, -2.0, 3.0, 0.5], context)
    y = XNode.DistVector([0.5, 2.0, -1.0, 4.0], context)
    @test !(x isa AbstractVector)
    @test fieldnames(typeof(x)) == (:data, :context)
    @test XNode.local_length(x) == XNode.global_length(x) == 4
    @test VI.scalartype(x) == VI.scalartype(typeof(x)) == Float64
    @test dot(x, y) ≈ dot(x.data, y.data)
    @test VI.inner(x, y) ≈ dot(x.data, y.data)
    @test norm(x) ≈ norm(x.data)
    @test norm(x, 2) ≈ norm(x.data)
    @test_throws ArgumentError norm(x, 1)
    @test VI.zerovector(x).data == zeros(4)
    @test eltype(VI.zerovector(x, ComplexF64)) == ComplexF64
    @test VI.zerovector!!(copy(x)).data == zeros(4)
    @test VI.zerovector!(copy(x)).data == zeros(4)
    @test VI.scale(x, 2).data == 2x.data
    @test VI.scale!(copy(x), 2).data == 2x.data
    @test VI.scale!(copy(y), x, 2).data == 2x.data
    @test VI.scale!!(copy(x), 2).data == 2x.data
    @test VI.scale!!(copy(y), x, 2).data == 2x.data
    for operation in (VI.add, VI.add!, VI.add!!)
        @test operation(copy(y), x, 2.0, -0.5).data ≈ 2x.data - 0.5y.data
    end
    xc = VI.scale!!(copy(x), 1 + 2im)
    @test eltype(xc) == ComplexF64
    @test xc.data ≈ (1 + 2im)x.data
    @test VI.scale!!(copy(y), xc, 2im).data ≈ 2im * xc.data
    @test VI.add!!(copy(y), xc, 2im, -0.5).data ≈ 2im * xc.data - 0.5y.data
    @test dot(xc, x) ≈ dot(xc.data, x.data)
    @test norm(xc) ≈ norm(xc.data)
    @test deepcopy(x).context.identity === context.identity
    @test copy(x).data !== x.data
    @test (x + y).data ≈ x.data + y.data
    @test (x - y).data ≈ x.data - y.data
    @test copyto!(copy(y), x).data == x.data
    @test axpy!(2, x, copy(y)).data ≈ y.data + 2x.data
    @test axpby!(2, x, -0.5, copy(y)).data ≈ 2x.data - 0.5y.data
    @test XNode.allgather_packed!(XNode.packed_workspace(x), x) == x.data
    @test_throws ArgumentError XNode.allgather_packed!(x.data, x)
    @test_throws DimensionMismatch XNode.allgather_packed!(zeros(3), x)
    @test_throws DimensionMismatch XNode.DistVector(zeros(3), context)
    other = XNode.DistVector(copy(y.data), XNode.DistContext(XNode.SerialTransport(), [4]))
    @test_throws ArgumentError dot(x, other)
    @test_throws ArgumentError VI.add(x, other)
    @test_throws ArgumentError VI.scale!!(x, other, 1)
    @test_throws ArgumentError copyto!(x, other)
    tiny = XNode.DistContext(XNode.SerialTransport(), [4]; max_workspace_bytes=16)
    @test_throws ArgumentError XNode.packed_workspace(tiny, Float64)
    @test_throws ArgumentError XNode.DistContext(XNode.SerialTransport(), [-1])
    @test_throws ArgumentError XNode.DistContext(XNode.SerialTransport(), [Int64(typemax(Int32)) + 1])
    @test_throws DimensionMismatch XNode.DistContext(XNode.SerialTransport(), [2, 2])
    empty_context = XNode.DistContext(XNode.SerialTransport(), [0])
    @test norm(XNode.DistVector(Float64[], empty_context)) == 0
    huge = XNode.DistVector([1e300, -1e300, 0.0, 0.0], context)
    @test norm(huge) ≈ sqrt(2) * 1e300
end

# A deterministic fake transport models two ranks with identical local pieces.
# It verifies that dot/norm use global reductions without storing global data.
struct RepeatedPieceTransport <: XNode.AbstractTransport end
XNode.transport_rank(::RepeatedPieceTransport) = 0
XNode.transport_size(::RepeatedPieceTransport) = 2
XNode.allreduce_sum(::RepeatedPieceTransport, x::Number) = 2x
XNode.allreduce_max(::RepeatedPieceTransport, x::Real) = x
@testset "Global reductions with local-only storage" begin
    context = XNode.DistContext(RepeatedPieceTransport(), [2, 2])
    x = XNode.DistVector([3.0, 4.0], context)
    @test length(x.data) == 2
    @test XNode.global_length(x) == 4
    @test context.displacements == (Int32(0), Int32(2))
    @test dot(x, x) == 50
    @test norm(x) ≈ sqrt(50)
    @test length(VI.zerovector(x).data) == 2
    @test length(VI.scale(x, im).data) == 2
    @test_throws ArgumentError XNode.DistContext(RepeatedPieceTransport(), [typemax(Int32), 1])
end

@testset "Unmodified KrylovKit.eigsolve with DistVector" begin
    # Off-diagonal complex phases exercise conjugation, promotion and reorthogonalization.
    n = 14
    A = Matrix(Hermitian(ComplexF64[
        i == j ? (i / 3 + sin(i)) :
        (sin(i + 2j) + im * cos(2i - j)) / (2 + abs(i - j))
        for i in 1:n, j in 1:n
    ]))
    context = XNode.DistContext(XNode.SerialTransport(), [n])
    x0 = XNode.DistVector([sin(i) for i in 1:n], context)
    packed = XNode.packed_workspace(context, ComplexF64)
    action(x) = begin
        # The actual kernel uses a separate explicit workspace, never a field of x.
        source = eltype(x) == ComplexF64 ? x : VI.scale(x, 1.0 + 0im)
        XNode.allgather_packed!(packed, source)
        XNode.DistVector(A * packed, context)
    end
    values, vectors, info = KrylovKit.eigsolve(action, x0, 3, :SR;
        ishermitian=true, krylovdim=n, maxiter=10, tol=1e-11)
    @test info.converged >= 3
    @test values[1:3] ≈ eigvals(Hermitian(A))[1:3] atol=1e-10
    for (value, vector) in zip(values[1:3], vectors[1:3])
        @test vector isa XNode.DistVector
        @test length(vector.data) == n
        @test norm(A * vector.data - value * vector.data) < 1e-10
        @test norm(vector) ≈ 1 atol=1e-12
    end
end

# Independent solver tasks rendezvous for every collective. Unlike the repeated
# piece test above, this exercises unequal pieces, complex reductions, gather
# order and identical Krylov control flow on ranks with no owned entries.
struct RendezvousTransport <: XNode.AbstractTransport
    rank::Int
    requests::Channel{Tuple{Int,Symbol,Any}}
    replies::Vector{Channel{Any}}
end
XNode.transport_rank(t::RendezvousTransport) = t.rank
XNode.transport_size(t::RendezvousTransport) = length(t.replies)
function rendezvous(t::RendezvousTransport, operation::Symbol, value)
    put!(t.requests, (t.rank, operation, value))
    result = take!(t.replies[t.rank + 1])
    result isa Exception && throw(result)
    return result
end
XNode.allreduce_sum(t::RendezvousTransport, value::Number) = rendezvous(t, :sum, value)
XNode.allreduce_max(t::RendezvousTransport, value::Real) = rendezvous(t, :max, value)
function XNode._allgather_packed!(t::RendezvousTransport, workspace, data, context)
    copyto!(workspace, rendezvous(t, :gather, copy(data)))
    return workspace
end

function concurrent_rank_eigsolve(A, counts)
    nranks = length(counts)
    requests = Channel{Tuple{Int,Symbol,Any}}(nranks)
    replies = [Channel{Any}(1) for _ in 1:nranks]
    results = Vector{Any}(undef, nranks)
    @sync begin
        @async begin
            while true
                batch = [take!(requests) for _ in 1:nranks]
                operations = [item[2] for item in batch]
                # An exception on one rank must release peers awaiting a collective.
                failed = findfirst(==(:error), operations)
                if failed !== nothing
                    for reply in replies
                        put!(reply, batch[failed][3])
                    end
                    break
                end
                if !all(==(operations[1]), operations)
                    failure = ErrorException("rank collective order diverged: $operations")
                    foreach(reply -> put!(reply, failure), replies)
                    break
                end
                operations[1] == :done && break
                sort!(batch; by=first)
                values = [item[3] for item in batch]
                answer = operations[1] == :sum ? sum(values) :
                         operations[1] == :max ? maximum(values) :
                         operations[1] == :gather ? vcat(values...) :
                         error("unknown test collective")
                foreach(reply -> put!(reply, answer), replies)
            end
        end
        for rank in 0:(nranks - 1)
            @async try
                transport = RendezvousTransport(rank, requests, replies)
                context = XNode.DistContext(transport, counts)
                firstrow = sum(counts[1:rank]) + 1
                rows = firstrow:(firstrow + counts[rank + 1] - 1)
                x0 = XNode.DistVector([sin(i) for i in rows], context)
                packed = XNode.packed_workspace(context, ComplexF64)
                action(x) = begin
                    source = eltype(x) == ComplexF64 ? x : VI.scale(x, 1.0 + 0im)
                    XNode.allgather_packed!(packed, source)
                    XNode.DistVector(A[rows, :] * packed, context)
                end
                results[rank + 1] = KrylovKit.eigsolve(action, x0, 3, :SR;
                    ishermitian=true, krylovdim=size(A, 1), maxiter=10, tol=1e-11)
                put!(requests, (rank, :done, nothing))
            catch failure
                results[rank + 1] = failure
                put!(requests, (rank, :error, failure))
            end
        end
    end
    foreach(result -> result isa Exception && throw(result), results)
    return results
end

@testset "Concurrent two-rank eigsolve, uneven and empty ownership" begin
    n = 14
    A = Matrix(Hermitian(ComplexF64[
        i == j ? i / 3 + sin(i) :
        (sin(i + 2j) + im * cos(2i - j)) / (2 + abs(i - j))
        for i in 1:n, j in 1:n
    ]))
    for counts in ([5, 9], [0, 14])
        results = concurrent_rank_eigsolve(A, counts)
        @test results[1][1] ≈ results[2][1]
        @test all(result -> result[3].converged >= 3, results)
        @test results[1][1][1:3] ≈ eigvals(Hermitian(A))[1:3] atol=1e-10
        for i in 1:3
            @test all(length(results[rank][2][i].data) == counts[rank] for rank in 1:2)
            full_vector = vcat((results[rank][2][i].data for rank in 1:2)...)
            @test norm(A * full_vector - results[1][1][i] * full_vector) < 1e-10
        end
    end
end
