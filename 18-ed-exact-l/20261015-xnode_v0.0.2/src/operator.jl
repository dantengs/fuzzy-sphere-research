# A compiled rank holds copied numeric slices and scalar descriptors only.
struct RankTerm{T}
    source_offset::Int
    n1::Int
    n2::Int
    a1::Int
    a2::Int
    coefficient::T
end

struct RankOperator{T}
    layout::RankLayout
    mode::Symbol
    matrices::Vector{Matrix{T}}
    terms::Vector{Vector{RankTerm{T}}}
    maxscratch::Int
    workers::Int
    memory::NamedTuple
end

Base.eltype(::RankOperator{T}) where T = T
memory_report(op::RankOperator) = op.memory

function _channel_il(cp,s,c,p)
    cp.sgsp[p].l_lookup[cp.idsec[p,s]][cp.chs[s][c][1,p]]
end

"""
    compile_rank(op, partition, rank; workers=Threads.nthreads(),
                 memory_budget_bytes=typemax(Int), replicated_input_buffers=2,
                 krylov_vectors=0, scalar_type=nothing, dry_run=false)

Copy only A1 output-column rows and A2 output-row rows needed by this owner.
Identical original array + exact row range requests share one copy (including
across the two parts). No original operator, segment space, view, or original
matrix survives compilation. Rank IDs are 1-based.

Memory accounting is numeric array payload: operator copies, two replicated
input buffers by default (packed and expanded), compact local output, bounded
per-worker scratch and `krylov_vectors` compact vectors. Julia object/BLAS/MPI
overheads are excluded; the budget is a preflight payload limit, not an RSS cap.
`dry_run=true` returns this payload report without allocating copied matrices.
"""
function compile_rank(op, partition::OwnerPartition, rank::Int;
                      workers::Int=Threads.nthreads(), memory_budget_bytes::Integer=typemax(Int),
                      replicated_input_buffers::Int=2, krylov_vectors::Int=0,
                      scalar_type=nothing, threshold::Real=sqrt(eps(Float64)), dry_run::Bool=false)
    1 <= rank <= length(partition) || throw(ArgumentError("rank must be in 1:$(length(partition))"))
    workers > 0 || throw(ArgumentError("workers must be positive"))
    replicated_input_buffers >= 0 || throw(ArgumentError("negative input-buffer count"))
    krylov_vectors >= 0 || throw(ArgumentError("negative Krylov-vector count"))
    memory_budget_bytes >= 0 || throw(ArgumentError("negative memory budget"))
    op.cpspd.dim == op.cpspf.dim == partition.layouts[rank].global_length ||
        throw(DimensionMismatch("partition/operator dimensions"))
    chs = channel_specs(op.cpspf)
    layout = partition.layouts[rank]
    inc = _incoming_work(op)
    # These temporary dictionaries/descriptors are never fields of RankOperator.
    original_ids = IdDict{Any,Int}()
    requested = Dict{Tuple{Int,Int,Int},Int}()
    slices = Tuple{Any,UnitRange{Int}}[]
    descriptors = [Tuple{Int,Int,Int,Int,Int,Any}[] for _ in layout.tiles]
    # Empty owners must still agree with nonempty owners on scalar type. Read
    # typed block-container metadata only; no segment values are copied here.
    inferred = promote_type(Float64,eltype(op.coeff))
    for sg in op.sgop
        isempty(sg.elmat) && continue
        grids = eltype(sg.elmat)
        blocks = eltype(grids)
        blockscalar = eltype(blocks)
        isconcretetype(blockscalar) && blockscalar <: Number &&
            (inferred = promote_type(inferred,blockscalar))
    end
    function request(A, rows)
        id = get!(original_ids,A,length(original_ids)+1)
        key = (id,first(rows),last(rows))
        get!(requested,key) do
            push!(slices,(A,rows))
            length(slices)
        end
    end
    maxscratch = 0
    for (it,tile) in enumerate(layout.tiles)
        ch = chs[tile.channel]
        (tile.off,tile.m1,tile.m2) == (ch.off,ch.m1,ch.m2) ||
            throw(ArgumentError("partition does not match operator channel dimensions"))
        il1 = _channel_il(op.cpspf,ch.isec,ch.ich,1)
        il2 = _channel_il(op.cpspf,ch.isec,ch.ich,2)
        for iw in inc[ch.isec]
            jsec,d,e = op.wklist[iw]
            for jch in eachindex(op.cpspd.chs[jsec])
                f = op.mat9j[d][e][ch.ich,jch]
                abs(f) < threshold && continue
                jl1 = _channel_il(op.cpspd,jsec,jch,1)
                jl2 = _channel_il(op.cpspd,jsec,jch,2)
                A1 = op.sgop[1,d].elmat[op.idel[d][1,e]][il1,jl1]
                A2 = op.sgop[2,d].elmat[op.idel[d][2,e]][il2,jl2]
                n1,n2 = size(A1,2),size(A2,2)
                size(A1,1)==tile.m1 && size(A2,1)==tile.m2 || throw(DimensionMismatch("segment output block"))
                srcoff = op.cpspd.ptr_st[jsec][jch]
                op.cpspd.ptr_st[jsec][jch+1]-srcoff == n1*n2 || throw(DimensionMismatch("segment input block"))
                coefficient = op.coeff[d]*f
                inferred = promote_type(inferred,eltype(A1),eltype(A2),typeof(coefficient))
                a1,a2 = request(A1,tile.cols),request(A2,tile.rows)
                push!(descriptors[it],(srcoff,n1,n2,a1,a2,coefficient))
                maxscratch = max(maxscratch,partition.mode == :row1 ? n2*length(tile.cols) : length(tile.rows)*n1)
            end
        end
    end
    T = scalar_type === nothing ? inferred : scalar_type
    T <: Union{Float32,Float64,ComplexF32,ComplexF64} || throw(ArgumentError("BLAS floating scalar type required"))
    nworkers = min(workers,max(length(layout.tiles),1))
    operator_bytes = sum(BigInt(length(rows))*size(A,2)*sizeof(T) for (A,rows) in slices; init=big(0))
    input_bytes = BigInt(replicated_input_buffers)*layout.global_length*sizeof(T)
    output_bytes = BigInt(length(layout))*sizeof(T)
    scratch_bytes = BigInt(nworkers)*maxscratch*sizeof(T)
    krylov_bytes = BigInt(krylov_vectors)*length(layout)*sizeof(T)
    total_bytes = operator_bytes+input_bytes+output_bytes+scratch_bytes+krylov_bytes
    total_bytes <= memory_budget_bytes || throw(ArgumentError("rank $rank numeric payload $total_bytes bytes exceeds budget $memory_budget_bytes (object/runtime overhead excluded)"))
    total_bytes <= typemax(Int) || throw(ArgumentError("memory payload exceeds addressable Int"))
    report = (operator_bytes=Int(operator_bytes),replicated_input_bytes=Int(input_bytes),
              local_output_bytes=Int(output_bytes),scratch_bytes=Int(scratch_bytes),
              krylov_bytes=Int(krylov_bytes),total_bytes=Int(total_bytes),
              unique_slices=length(slices),tile_count=length(layout.tiles),workers=nworkers,
              replicated_input_buffers=replicated_input_buffers,krylov_vectors=krylov_vectors,
              excludes_object_overhead=true)
    dry_run && return report
    matrices = Matrix{T}[Matrix{T}(view(A,rows,:)) for (A,rows) in slices]
    terms = [[RankTerm{T}(s,n1,n2,a1,a2,T(c)) for (s,n1,n2,a1,a2,c) in ds] for ds in descriptors]
    RankOperator{T}(layout,partition.mode,matrices,terms,maxscratch,nworkers,report)
end

"""Allocate only per-worker intermediate GEMM scratch; never a global output vector."""
rank_scratch(op::RankOperator{T}; workers::Int=op.workers) where T =
    [Vector{T}(undef,op.maxscratch) for _ in 1:workers]

function _tile_mul!(ylocal,op::RankOperator{T},xglobal,it,scr) where T
    tile = op.layout.tiles[it]
    nr,nc = length(tile.rows),length(tile.cols)
    Y = reshape(view(ylocal,tile.local_offset:tile.local_offset+nr*nc-1),nr,nc)
    for term in op.terms[it]
        X = reshape(view(xglobal,term.source_offset:term.source_offset+term.n1*term.n2-1),term.n2,term.n1)
        A1,A2 = op.matrices[term.a1],op.matrices[term.a2]
        if op.mode == :row1
            W = reshape(view(scr,1:term.n2*nc),term.n2,nc)
            mul!(W,X,transpose(A1))
            mul!(Y,A2,W,term.coefficient,one(T))
        else
            W = reshape(view(scr,1:nr*term.n1),nr,term.n1)
            mul!(W,A2,X)
            mul!(Y,W,transpose(A1),term.coefficient,one(T))
        end
    end
    nothing
end

"""
    local_mul!(ylocal, rankop, xglobal; workers=rankop.workers, scratch=nothing)

Compute disjoint compact owned outputs. Thread workers use bounded independent
scratch. Caller controls BLAS threading; this routine never mutates BLAS state.
`scratch`, if supplied, is a vector of work vectors from `rank_scratch`.
"""
function local_mul!(ylocal::AbstractVector{T},op::RankOperator{T},xglobal::AbstractVector{T};
                    workers::Int=op.workers,scratch=nothing) where T
    length(ylocal)==length(op.layout) || throw(DimensionMismatch("local output length"))
    length(xglobal)==op.layout.global_length || throw(DimensionMismatch("global input length"))
    Base.mightalias(ylocal,xglobal) && throw(ArgumentError("input and output must not alias"))
    1 <= workers <= op.workers || throw(ArgumentError("workers must be within compiled scratch budget 1:$(op.workers)"))
    nt = length(op.layout.tiles)
    nworkers = min(workers,max(nt,1))
    work = scratch === nothing ? rank_scratch(op;workers=nworkers) : scratch
    length(work)>=nworkers && all(v->length(v)>=op.maxscratch,view(work,1:nworkers)) ||
        throw(DimensionMismatch("scratch buffer count or length"))
    for i in 1:nworkers
        eltype(work[i]) == T || throw(ArgumentError("scratch scalar type"))
        (Base.mightalias(work[i],ylocal)||Base.mightalias(work[i],xglobal)) && throw(ArgumentError("scratch must not alias vectors"))
        any(j->Base.mightalias(work[i],work[j]),1:i-1) && throw(ArgumentError("worker scratch buffers must not alias"))
    end
    fill!(ylocal,zero(T))
    if nworkers == 1
        for it in 1:nt
            _tile_mul!(ylocal,op,xglobal,it,work[1])
        end
    else
        next = Threads.Atomic{Int}(0)
        @sync for w in 1:nworkers
            Threads.@spawn begin
                while true
                    it = Threads.atomic_add!(next,1)+1
                    it > nt && break
                    _tile_mul!(ylocal,op,xglobal,it,work[w])
                end
            end
        end
    end
    ylocal
end
