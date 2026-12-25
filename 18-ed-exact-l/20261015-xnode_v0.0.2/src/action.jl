"""Persistent input/scratch buffers shared by all applications, never by Krylov vectors.

Not reentrant: call one action serially from the MPI-initializing thread. Local
tile contractions may use worker threads. Returned local output is independent.
"""
struct DistributedAction{T,O,C}
    operator::O
    partition::OwnerPartition
    context::C
    packed::Vector{T}
    expanded::Vector{T}
    scratch::Vector{Vector{T}}
end

function DistributedAction(op::RankOperator{T}, partition::OwnerPartition, context::DistContext;
                           memory_budget_bytes::Integer,
                           vector_slots::Int=0, overhead_bytes::Integer=0) where T
    counts = [local_length(l) for l in partition.layouts]
    Tuple(Int32.(counts)) == context.counts || throw(DimensionMismatch("partition/context counts"))
    op.layout == partition.layouts[context.rank+1] || throw(ArgumentError("operator owner/layout differs from context"))
    op.layout.global_length == global_length(context) || throw(DimensionMismatch("global layout length"))
    vector_slots >= 0 && overhead_bytes >= 0 || throw(ArgumentError("negative memory reserve"))
    # Recompute actual runtime allocation envelope rather than trusting compile-time
    # vector/buffer count options. summarysize includes shard's descriptors/layout.
    bytes = BigInt(Base.summarysize(op)) + Base.summarysize(partition) + overhead_bytes +
            2big(sizeof(T))*global_length(context) + big(sizeof(T))*op.maxscratch*op.workers +
            big(sizeof(T))*(vector_slots+1)*local_length(context)
    bytes <= memory_budget_bytes || throw(ArgumentError("runtime envelope $bytes exceeds budget $memory_budget_bytes bytes"))
    packed = packed_workspace(context,T)
    expanded = Vector{T}(undef,global_length(context))
    DistributedAction(op,partition,context,packed,expanded,rank_scratch(op))
end

function (action::DistributedAction{T})(x::DistVector{T}) where T
    x.context.identity === action.context.identity || throw(ArgumentError("action/vector context mismatch"))
    allgather_packed!(action.packed,x)
    for (r,layout) in enumerate(action.partition.layouts)
        start = Int(action.context.displacements[r])+1
        unpack_owned!(action.expanded,layout,view(action.packed,start:start+local_length(layout)-1))
    end
    y = Vector{T}(undef,local_length(x))
    local_mul!(y,action.operator,action.expanded;scratch=action.scratch)
    DistVector(y,action.context)
end

"""Evaluate both exact contraction orientations without copying operator arrays.

Reject candidates exceeding any owner's payload budget. Choose the feasible
orientation with the smaller maximum resident payload, then maximum rank work.
This is a heuristic partition with a hard feasibility check, not a claim of
optimal operator placement. budgets include only payload; reserve overhead first.
"""
function choose_partition(op; ranks::Int, budgets::AbstractVector{<:Integer},
                          krylov_vectors::Int, workers::Int=Threads.nthreads(), granularity::Int=4)
    length(budgets)==ranks || throw(DimensionMismatch("one memory budget per rank"))
    candidates = []
    diagnostics = []
    for mode in (:row1,:row2)
        p = owner_partition(op;ranks,mode,granularity)
        reports = [compile_rank(op,p,r;workers,krylov_vectors,dry_run=true) for r in 1:ranks]
        feasible = all(reports[r].total_bytes <= budgets[r] for r in 1:ranks)
        push!(diagnostics,(mode=mode,feasible=feasible,reports=reports))
        feasible && push!(candidates,(partition=p,reports=reports))
    end
    isempty(candidates) && throw(ArgumentError("neither row1 nor row2 fits payload budgets; increase ranks or reduce vector window. estimates=$(diagnostics)"))
    sort!(candidates;by=x->(maximum(m.total_bytes for m in x.reports),maximum(x.partition.costs)))
    (partition=candidates[1].partition,reports=candidates[1].reports,candidates=diagnostics)
end
