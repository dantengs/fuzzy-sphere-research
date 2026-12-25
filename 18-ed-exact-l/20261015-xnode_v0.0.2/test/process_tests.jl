# Standalone, bounded, real OS-process validation. Only Julia Distributed is
# used as the test transport; this does not claim to validate an MPI runtime.
if !isdefined(Main, :XNode)
    Base.include(Main, joinpath(@__DIR__, "..", "src", "XNode.jl"))
end

module XNodeProcessTests
using Distributed
using LinearAlgebra
using Test
using KrylovKit
using ..XNode

struct ProcessTransport <: XNode.AbstractTransport
    rank::Int
    requests::RemoteChannel
    replies::Vector{RemoteChannel}
end
XNode.transport_rank(t::ProcessTransport) = t.rank
XNode.transport_size(t::ProcessTransport) = length(t.replies)
function collective(t::ProcessTransport, operation::Symbol, value)
    put!(t.requests, (t.rank, operation, value))
    result = take!(t.replies[t.rank + 1])
    result isa Exception && throw(result)
    return result
end
XNode.allreduce_sum(t::ProcessTransport, value::Number) = collective(t, :sum, value)
XNode.allreduce_max(t::ProcessTransport, value::Real) = collective(t, :max, value)
function XNode._allgather_packed!(t::ProcessTransport, workspace, data, context)
    copyto!(workspace, collective(t, :gather, data))
    return workspace
end

function take_before(channel, deadline)
    remaining = deadline - time()
    remaining > 0 || error("multi-process collective deadline expired")
    timedwait(() -> isready(channel), remaining; pollint=0.01) == :ok ||
        error("multi-process collective timed out")
    return take!(channel)
end

function coordinate(requests, replies, deadline)
    nranks = length(replies)
    collective_count = 0
    try
        while true
            batch = [take_before(requests, deadline) for _ in 1:nranks]
            operations = [item[2] for item in batch]
            failed = findfirst(==(:error), operations)
            failed === nothing || error("worker $(batch[failed][1]) failed: $(batch[failed][3])")
            all(==(operations[1]), operations) || error("rank collective order diverged: $operations")
            sort!(batch; by=first)
            first.(batch) == collect(0:(nranks - 1)) || error("duplicate or missing collective rank")
            operations[1] == :done && return collective_count
            values = [item[3] for item in batch]
            answer = operations[1] == :sum ? sum(values) :
                     operations[1] == :max ? maximum(values) :
                     operations[1] == :gather ? vcat(values...) :
                     error("unknown collective $(operations[1])")
            foreach(reply -> put!(reply, answer), replies)
            collective_count += 1
        end
    catch failure
        # Only the coordinator writes replies; never block cleanup on an unread
        # previous result. Removing workers in finally releases remaining waits.
        for reply in replies
            isready(reply) || put!(reply, ErrorException(sprint(showerror, failure)))
        end
        rethrow()
    end
end

"""Called remotely with a shard path and metadata, never the full operator."""
function solve_rank(directory, rank, requests, replies, budget, requested)
    try
        BLAS.set_num_threads(1)
        shard = XNode.read_shard(directory, rank; max_file_bytes=budget)
        op, partition = shard.operator, shard.partition
        counts = [XNode.local_length(layout) for layout in partition.layouts]
        transport = ProcessTransport(rank - 1, requests, replies)
        context = XNode.DistContext(transport, counts; max_workspace_bytes=budget)
        action = XNode.DistributedAction(op, partition, context;
            memory_budget_bytes=budget, vector_slots=36, overhead_bytes=1024^2)
        # Deterministic nonzero initial guess generated directly in owned order.
        x0 = XNode.DistVector(Vector{ComplexF64}(undef, counts[rank]), context)
        for tile in op.layout.tiles
            p = tile.local_offset
            for j in tile.cols, i in tile.rows
                globalindex = tile.off + (j - 1) * tile.m2 + i - 1
                x0.data[p] = sin(globalindex) + im * cos(2globalindex)
                p += 1
            end
        end
        values, vectors, info = KrylovKit.eigsolve(action, x0, requested, :SR;
            ishermitian=true, krylovdim=XNode.global_length(context), maxiter=8, tol=1e-11)
        result = (pid=myid(), os_pid=getpid(), values=values[1:requested],
            pieces=[copy(vector.data) for vector in vectors[1:requested]],
            converged=info.converged, normres=info.normres[1:requested],
            local_length=counts[rank], global_length=XNode.global_length(context),
            vector_fields=fieldnames(typeof(vectors[1])),
            operator_fields=fieldnames(typeof(op)),
            operator_bytes=op.memory.operator_bytes,
            matrix_shapes=size.(op.matrices),
            original_library_loaded=isdefined(Main, :FuzzifiED),
            threads=Threads.nthreads(), blas_threads=BLAS.get_num_threads())
        put!(requests, (rank - 1, :done, nothing))
        return result
    catch failure
        put!(requests, (rank - 1, :error, sprint(showerror, failure)))
        rethrow()
    end
end

"""A nontrivial 30D Hermitian two-part operator, constructed on the master only."""
function synthetic_fixture()
    m1, m2 = 6, 5
    hermitian_factor(m, phase) = ComplexF64[
        i == j ? i + 0.13sin(i) :
        0.2cos(i + j) + im * phase * sin(i - j)
        for i in 1:m, j in 1:m
    ]
    H1, H2 = hermitian_factor(m1, 0.11), hermitian_factor(m2, -0.07)
    C1 = ComplexF64[cos(i + j) / (1 + abs(i - j)) for i in 1:m1, j in 1:m1]
    C2 = ComplexF64[sin(i + j) / (1 + abs(i - j)) for i in 1:m2, j in 1:m2]
    A1 = [H1, Matrix{ComplexF64}(I, m1, m1), C1]
    A2 = [Matrix{ComplexF64}(I, m2, m2), H2, C2]
    seg(m) = (ptr_st=[[1, m + 1]], l_lookup=[Dict(1 => 1)])
    cp = (np=2, idsec=ones(Int, 2, 1), sgsp=[seg(m1), seg(m2)],
        chs=[[reshape([1, 0, 1, 0], 2, 2)]], ptr_st=[[1, m1 * m2 + 1]], dim=m1 * m2)
    sgop = Matrix{Any}(undef, 2, 3)
    for d in 1:3
        sgop[1, d] = (elmat=[reshape([A1[d]], 1, 1)],)
        sgop[2, d] = (elmat=[reshape([A2[d]], 1, 1)],)
    end
    coefficients = ComplexF64[1, 1.17, 0.12]
    op = (cpspf=cp, cpspd=cp, wklist=[(1, d, 1) for d in 1:3],
        rowid=[[1] for _ in 1:3], idel=[ones(Int, 2, 1) for _ in 1:3],
        mat9j=[[ones(1, 1)] for _ in 1:3], coeff=coefficients, sgop=sgop)
    dense = sum(coefficients[d] * kron(A1[d], A2[d]) for d in 1:3)
    return op, dense, sum(sizeof, A1) + sum(sizeof, A2)
end

function run_process_tests(; timeout_seconds=75.0)
    myid() == 1 || error("run the process test from the master process")
    project = abspath(joinpath(@__DIR__, "..", "env"))
    source = abspath(@__FILE__)
    exeflags = Cmd(["--startup-file=no", "--compiled-modules=no", "--project=$project", "--threads=1"])
    depot = join(DEPOT_PATH, Sys.iswindows() ? ';' : ':')
    owned_workers = Int[]
    summaries = NamedTuple[]
    coordinator = nothing
    try
        append!(owned_workers, addprocs(2; exename=joinpath(Sys.BINDIR, Base.julia_exename()),
            exeflags=exeflags, env=["JULIA_DEPOT_PATH" => depot, "JULIA_WORKER_TIMEOUT" => "40"],
            enable_threaded_blas=false, lazy=false))
        loads = [remotecall(Base.include, pid, Main, source) for pid in owned_workers]
        for future in loads
            timedwait(() -> isready(future), timeout_seconds; pollint=0.02) == :ok ||
                error("worker module load timed out")
            fetch(future)
        end
        op, dense, full_operator_payload = synthetic_fixture()
        budget, requested = 64 * 1024^2, 3
        @testset "Real two-process owner-computes eigsolve" begin
            @test ishermitian(dense)
            for mode in (:row1, :row2)
                partition = XNode.owner_partition(op; ranks=2, mode=mode, granularity=4)
                mktempdir() do temporary
                    directory = joinpath(temporary, "shards")
                    XNode.write_shards(directory, op, partition; budgets=fill(budget, 2),
                        krylov_vectors=36, workers=1,
                        provenance=Dict("test" => "real local processes", "mode" => string(mode)))
                    requests = RemoteChannel(() -> Channel{Tuple{Int,Symbol,Any}}(2), myid())
                    replies = [RemoteChannel(() -> Channel{Any}(1), myid()) for _ in 1:2]
                    deadline = time() + timeout_seconds
                    coordinator = @async coordinate(requests, replies, deadline)
                    futures = [remotecall(solve_rank, owned_workers[rank], directory, rank,
                        requests, replies, budget, requested) for rank in 1:2]
                    for future in futures
                        remaining = max(deadline - time(), 0.01)
                        timedwait(() -> isready(future), remaining; pollint=0.02) == :ok ||
                            error("worker eigsolve timed out")
                    end
                    results = fetch.(futures)
                    timedwait(() -> istaskdone(coordinator), max(deadline - time(), 0.01);
                        pollint=0.01) == :ok || error("collective coordinator timed out")
                    collectives = fetch(coordinator)
                    @test collectives > 0
                    @test length(unique(result.os_pid for result in results)) == 2
                    @test all(result -> result.os_pid != getpid(), results)
                    @test all(result -> result.threads == result.blas_threads == 1, results)
                    @test all(result -> result.converged >= requested, results)
                    @test results[1].values ≈ results[2].values atol=1e-12
                    @test results[1].values ≈ eigvals(Hermitian(dense))[1:requested] atol=1e-10
                    assembled = zeros(ComplexF64, size(dense, 1), requested)
                    for rank in 1:2
                        result = results[rank]
                        @test result.local_length == XNode.local_length(partition.layouts[rank])
                        @test result.local_length < result.global_length
                        @test result.vector_fields == (:data, :context)
                        @test all(length(piece) == result.local_length for piece in result.pieces)
                        @test !result.original_library_loaded
                        @test !any(field -> field in (:cpspd, :cpspf, :sgop), result.operator_fields)
                        @test result.operator_bytes < full_operator_payload
                        @test all(shape -> shape != size(dense), result.matrix_shapes)
                        for i in 1:requested
                            XNode.unpack_owned!(view(assembled, :, i), partition.layouts[rank], result.pieces[i])
                        end
                    end
                    residual = norm(dense * assembled - assembled * Diagonal(results[1].values))
                    orthogonality = norm(assembled' * assembled - I)
                    @test residual < 1e-10
                    @test orthogonality < 1e-11
                    push!(summaries, (mode=mode, pids=[r.os_pid for r in results],
                        local_lengths=[r.local_length for r in results],
                        global_length=size(dense, 1), residual=residual,
                        orthogonality=orthogonality, collectives=collectives))
                    println("PROCESS_RESULT ", summaries[end])
                end
            end
        end
    finally
        # Remove only the processes created here, even after a failed assertion,
        # timed-out worker or broken collective. Existing user workers survive.
        live_owned = intersect(owned_workers, workers())
        isempty(live_owned) || rmprocs(live_owned; waitfor=10)
        if coordinator !== nothing && !istaskdone(coordinator)
            schedule(coordinator, InterruptException(); error=true)
        end
    end
    return summaries
end
end # module

if XNodeProcessTests.myid() == 1 && abspath(PROGRAM_FILE) == abspath(@__FILE__)
    XNodeProcessTests.run_process_tests()
end
