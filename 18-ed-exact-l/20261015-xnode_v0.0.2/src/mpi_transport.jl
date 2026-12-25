# Optional: include this file only in an environment containing MPI.jl, after
# vector.jl. The serial package load never imports or initializes MPI.
import MPI

"""
    MPITransport(comm=MPI.COMM_WORLD)

Blocking, funneled MPI transport. The application initializes MPI on Julia's
main thread (for example `MPI.Init(threadlevel=:funneled)`) and calls the Krylov
solver on the task constructing this transport. Collectives are forbidden in
worker tasks and threaded local kernels. This transport never initializes or
finalizes the MPI runtime and never owns/frees the supplied communicator.

API references: https://juliaparallel.org/MPI.jl/stable/reference/collective/
and https://juliaparallel.org/MPI.jl/stable/reference/environment/.
"""
struct MPITransport <: AbstractTransport
    comm::MPI.Comm
    rank::Int
    size::Int
    owner_thread::Int
    owner_task::Task
    function MPITransport(comm::MPI.Comm=MPI.COMM_WORLD)
        Threads.threadid() == 1 || throw(ArgumentError("construct MPITransport on Julia's main thread"))
        MPI.Initialized() || throw(ArgumentError("initialize MPI before constructing MPITransport"))
        MPI.Finalized() && throw(ArgumentError("MPI has already been finalized"))
        MPI.Is_thread_main() || throw(ArgumentError("MPITransport must be constructed on the MPI initialization thread"))
        level = MPI.Query_thread()
        if Threads.nthreads() > 1 && level == MPI.THREAD_SINGLE
            throw(ArgumentError("multi-threaded local kernels require at least MPI THREAD_FUNNELED support"))
        end
        return new(comm, MPI.Comm_rank(comm), MPI.Comm_size(comm),
                   Threads.threadid(), current_task())
    end
end

transport_rank(transport::MPITransport) = transport.rank
transport_size(transport::MPITransport) = transport.size

function _assert_collective_thread(transport::MPITransport)
    # Check Julia state first, before making any MPI call from an unsafe worker.
    Threads.threadid() == transport.owner_thread || throw(ArgumentError("MPI collective called from a worker thread"))
    current_task() === transport.owner_task || throw(ArgumentError("MPI collective called outside the transport's owner task"))
    MPI.Finalized() && throw(ArgumentError("MPI has already been finalized"))
    return nothing
end

function allreduce_sum(transport::MPITransport, value::Number)
    _assert_collective_thread(transport)
    return MPI.Allreduce(value, MPI.SUM, transport.comm)
end
function allreduce_max(transport::MPITransport, value::Real)
    _assert_collective_thread(transport)
    return MPI.Allreduce(value, MPI.MAX, transport.comm)
end

function _validate_transport_context(transport::MPITransport, context::DistContext)
    _assert_collective_thread(transport)
    counts = collect(context.counts)
    lo = MPI.Allreduce(counts, MPI.MIN, transport.comm)
    hi = MPI.Allreduce(counts, MPI.MAX, transport.comm)
    lo == hi || throw(ArgumentError("ranks supplied inconsistent ownership counts"))
    return nothing
end

function _allgather_packed!(transport::MPITransport, workspace::Vector{T},
                            data::Vector{T}, context::DistContext) where {T}
    _assert_collective_thread(transport)
    # DistContext already checks every count, displacement, total length and
    # memory budget. No hidden full-size scratch or per-vector global copy.
    recv = MPI.VBuffer(workspace, collect(context.counts), collect(context.displacements))
    MPI.Allgatherv!(data, recv, transport.comm)
    return workspace
end
