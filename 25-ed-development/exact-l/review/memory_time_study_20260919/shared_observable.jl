module SharedObservablePrototype
using LinearAlgebra, SO5DQCP
import FuzzySphereCore
export SharedObservable, workspace_bytes

"""Research-only real/complex bilinear action with one layout workspace shared
between serial flavour terms. Factor matrices and physical coefficients are
unchanged. Separate instances are required for concurrent applications.
Construction from an existing ObservableSum is for verification; a production
builder must emit this layout directly to avoid the old construction peak.
"""
struct SharedObservable
    source::SO5DQCP.BlockLazySector
    target::SO5DQCP.BlockLazySector
    inputs::Vector{Matrix{Float64}}
    outputs::Vector{Matrix{Float64}}
    terms::Vector{Tuple{ComplexF64,SO5DQCP.DensityTensor}}
    parallel::Bool
end
Base.size(A::SharedObservable)=(A.target.dim,A.source.dim)
Base.size(A::SharedObservable,d::Integer)=d==1 ? A.target.dim : d==2 ? A.source.dim : d>2 ? 1 : throw(ArgumentError("dimension must be positive"))
FuzzySphereCore.action_workspace(::SharedObservable)=throw(ArgumentError("research prototype: construct an independent SharedObservable for each concurrent application"))
function SharedObservable(A::SO5DQCP.ObservableSum;parallel=false)
    isempty(A.terms) && throw(ArgumentError("prototype requires nonempty terms"))
    firstB=last(first(A.terms))
    firstB isa SO5DQCP.DensityTensor || throw(ArgumentError("DensityTensor terms required"))
    src,dst=firstB.source,firstB.target
    X=[zeros(g.dim24,g.dim13) for g in src.groups]
    Y=[zeros(g.dim24,g.dim13) for g in dst.groups]
    scratch=[Dict{Tuple{Int,Int},Matrix{Float64}}() for _ in dst.groups]
    terms=Tuple{ComplexF64,SO5DQCP.DensityTensor}[]
    for (c,B) in A.terms
        B isa SO5DQCP.DensityTensor || throw(ArgumentError("DensityTensor terms required"))
        B.source === src && B.target === dst || throw(ArgumentError("all terms must share exact layouts"))
        owners=[[SO5DQCP.Contraction(t.input,t.coefficient,t.left,t.right,
                 get!(() -> zeros(size(t.scratch)),scratch[gi],size(t.scratch)))
                 for t in ts] for (gi,ts) in enumerate(B.owners)]
        push!(terms,(c,SO5DQCP.DensityTensor(src,dst,B.two_rank,X,Y,owners,parallel)))
    end
    SharedObservable(src,dst,X,Y,terms,parallel)
end

function gather_part!(A,x,part)
    for (gi,g) in enumerate(A.source.groups), (ci,r,c) in g.placements
        ch=A.source.channels[ci]; nr=SO5DQCP.m24(ch); nc=SO5DQCP.m13(ch)
        @inbounds for j in 1:nc,i in 1:nr
            A.inputs[gi][r+i,c+j]=part(x[ch.offset+(j-1)*nr+i])
        end
    end
end
function scatter_add!(y,A,gi,c)
    for (ci,r,co) in A.target.groups[gi].placements
        ch=A.target.channels[ci]; nr=SO5DQCP.m24(ch); nc=SO5DQCP.m13(ch)
        @inbounds for j in 1:nc,i in 1:nr
            y[ch.offset+(j-1)*nr+i]+=c*A.outputs[gi][r+i,co+j]
        end
    end
end
function apply_part!(y,A,x,part,phase)
    gather_part!(A,x,part)
    for (c,B) in A.terms
        if A.parallel && Threads.nthreads()>1
            Threads.@threads :dynamic for gi in eachindex(B.owners)
                SO5DQCP.contract_owner!(B,gi)
                scatter_add!(y,A,gi,phase*c)
            end
        else
            for gi in eachindex(B.owners)
                SO5DQCP.contract_owner!(B,gi)
                scatter_add!(y,A,gi,phase*c)
            end
        end
    end
    y
end
function LinearAlgebra.mul!(y::AbstractVector{ComplexF64},A::SharedObservable,x::AbstractVector)
    eltype(x) in (Float64,ComplexF64) || throw(ArgumentError("prototype supports Float64/ComplexF64 input only"))
    Base.require_one_based_indexing(x,y)
    length(y)==A.target.dim && length(x)==A.source.dim || throw(DimensionMismatch())
    Base.mightalias(x,y) && throw(ArgumentError("input/output must not alias"))
    fill!(y,0)
    apply_part!(y,A,x,real,1.0)
    eltype(x)<:Complex && apply_part!(y,A,x,imag,im)
    y
end

"""Reachable mutable numeric work buffers only. Excludes shared mathematical
factors, sectors, the caller's x/y, allocator overhead, and runtime/GC memory.
"""
function workspace_bytes(A)
    arrays=IdDict{Any,Nothing}()
    add(v)=(arrays[v]=nothing)
    if A isa SO5DQCP.ObservableSum
        add(A.ws.bx); add(A.ws.by)
    end
    for (_,B) in A.terms
        foreach(add,B.inputs); foreach(add,B.outputs)
        for ts in B.owners,t in ts; add(t.scratch); end
    end
    sum(sizeof(v) for v in keys(arrays);init=0)
end
end
