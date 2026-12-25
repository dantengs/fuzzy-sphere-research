"""Rectangular neutral one-body tensor; rows target, columns source.
Orbital convention: CG(j m1,j -m2|k q)(-1)^(j+m2), matching t_terms.
"""
struct TensorLayout
    N::Int
    dim::Int
    channels::Vector{FourChannel}
    groups::Vector{CoupledGroup}
end
TensorLayout(s::BlockLazySector)=TensorLayout(s.N,s.dim,s.channels,s.groups)
struct DensityTensor <: AbstractMatrix{Float64}
    source::TensorLayout
    target::TensorLayout
    two_rank::Int
    inputs::Vector{Matrix{Float64}}
    outputs::Vector{Matrix{Float64}}
    owners::Vector{Vector{Contraction}}
    parallel::Bool
    tiles::Vector{OwnerTile}
    contractions::Vector{Vector{Int}}
    source_layouts::Vector{Vector{Int}}
    target_layouts::Vector{Vector{Int}}
end
function DensityTensor(source::TensorLayout,target::TensorLayout,k,X,Y,owners,parallel::Bool)
    costs=[sum((2.0*size(t.left,1)*size(t.left,2)*size(t.right,2)+
                2.0*size(t.left,1)*size(t.right,2)*size(t.right,1) for t in ts);init=0.0) for ts in owners]
    targetcost=max(262144.0,sum(costs)/max(1,4*Threads.nthreads()))
    tiles=OwnerTile[];tilecost=Float64[]
    for gi in eachindex(owners)
        nr=size(Y[gi],1)
        parts=parallel ? min(nr,max(1,ceil(Int,costs[gi]/targetcost))) : 1
        for p in 1:parts
            rows=(fld((p-1)*nr,parts)+1):fld(p*nr,parts)
            push!(tiles,OwnerTile(gi,rows));push!(tilecost,costs[gi]*length(rows)/max(1,nr))
        end
    end
    layoutbins(s)=action_bins([sum(channel_size(s.channels[ci]) for (ci,_,_) in g.placements;init=0) for g in s.groups])
    DensityTensor(source,target,k,X,Y,owners,parallel,tiles,action_bins(tilecost),layoutbins(source),layoutbins(target))
end
DensityTensor(source::BlockLazySector,target::BlockLazySector,args...)=
    DensityTensor(TensorLayout(source),TensorLayout(target),args...)
Base.size(A::DensityTensor)=(A.target.dim,A.source.dim)
function LinearAlgebra.mul!(y::AbstractVector{Float64},A::DensityTensor,x::AbstractVector{Float64})
    length(x)==A.source.dim && length(y)==A.target.dim || throw(DimensionMismatch())
    if A.parallel && Threads.nthreads()>1
        if A.source.dim>=32768
            Threads.@threads :dynamic for b in eachindex(A.source_layouts)
                gather_layout!(A.inputs,A.source,x,A.source_layouts[b])
            end
        else
            gather_layout!(A.inputs,A.source,x)
        end
        Threads.@threads :dynamic for b in eachindex(A.contractions)
            for ti in A.contractions[b];contract_tile!(A,A.tiles[ti]);end
        end
        if A.target.dim>=32768
            Threads.@threads :dynamic for b in eachindex(A.target_layouts)
                scatter_layout!(y,A.target,A.outputs,A.target_layouts[b])
            end
        else
            scatter_layout!(y,A.target,A.outputs)
        end
    else
        gather_layout!(A.inputs,A.source,x)
        for gi in eachindex(A.owners);contract_owner!(A,gi);end
        scatter_layout!(y,A.target,A.outputs)
    end
    y
end
Base.:*(A::DensityTensor,x::AbstractVector{Float64})=mul!(zeros(size(A,1)),A,x)
function action_workspace(A::DensityTensor)
    buffers=IdDict{Matrix{Float64},Matrix{Float64}}()
    DensityTensor(A.source,A.target,A.two_rank,[zeros(size(x)) for x in A.inputs],
      [similar(y) for y in A.outputs],
      [[Contraction(t.input,t.coefficient,t.left,t.right,get!(() -> similar(t.scratch),buffers,t.scratch)) for t in ts] for ts in A.owners],A.parallel)
end
function _density_reduced(source,target,two_rank,weights,scale,parallel)
    source.N==target.N || throw(ArgumentError("source and target must share N"))
    (source.q1,source.q2)==(target.q1,target.q2) || throw(ArgumentError("diagonal flavour density preserves both charges"))
    length(weights)==4 || throw(ArgumentError("four flavour weights are required"))
    all(isreal,weights) || throw(ArgumentError("this real action requires real flavour weights"))
    0<=two_rank<=2(source.N-1) && iseven(two_rank) || throw(ArgumentError("invalid doubled one-body tensor rank"))
    X=[zeros(g.dim24,g.dim13) for g in source.groups]
    Y=[zeros(g.dim24,g.dim13) for g in target.groups]
    owners=[Contraction[] for g in target.groups]
    triangle(source.two_L,two_rank,target.two_L) && !iszero(scale) || return DensityTensor(source,target,two_rank,X,Y,owners,parallel)
    sl=build_cluster_layouts(source.channels); tl=build_cluster_layouts(target.channels)
    cache=Dict{Any,Matrix{Float64}}(); scratch=[Dict{Tuple{Int,Int},Matrix{Float64}}() for g in target.groups]
    function block(ok,ik,active)
        get!(cache,(ok,ik,active)) do
            o=tl[ok]; i=sl[ik]; B=zeros(o.dim,i.dim)
            for os in o.states, ins in i.states
                R=cluster_density(source.transition_sector.tower,os,ins,two_rank,active)
                R===nothing && continue
                ro=o.offsets[cluster_key(os)]; ci=i.offsets[cluster_key(ins)]
                @views B[ro+1:ro+size(R,1),ci+1:ci+size(R,2)] .+= R
            end
            B
        end
    end
    identities=Dict{Int,Matrix{Float64}}()
    eye(n)=get!(() -> Matrix{Float64}(I,n,n),identities,n)
    function add(oi,ii,coefficient,R13,R24)
        abs(coefficient)>1e-15 && maximum(abs,R13)>1e-14 && maximum(abs,R24)>1e-14 || return
        tmp=get!(() -> zeros(size(R24,1),size(R13,2)),scratch[oi],(size(R24,1),size(R13,2)))
        push!(owners[oi],Contraction(ii,coefficient,R24,R13,tmp))
    end
    Li=source.two_L; Lo=target.two_L; k=two_rank
    for (ii,i) in enumerate(source.groups), (oi,o) in enumerate(target.groups)
        i.key[1:4]==o.key[1:4] || continue
        if i.cluster24_key==o.cluster24_key
            i.dim24==o.dim24 || error("spectator multiplicities disagree")
            a=scale*sqrt((Li+1.0)*(Lo+1.0)*(k+1.0)*(i.key[6]+1.0))*
              ninej(i.key[5],i.key[6],Li,k,0,k,o.key[5],i.key[6],Lo)
            for (f,active) in ((1,:a),(3,:b))
                iszero(weights[f]) || add(oi,ii,a*weights[f],block(o.cluster13_key,i.cluster13_key,active),eye(i.dim24))
            end
        end
        if i.cluster13_key==o.cluster13_key
            i.dim13==o.dim13 || error("spectator multiplicities disagree")
            a=scale*sqrt((Li+1.0)*(Lo+1.0)*(k+1.0)*(i.key[5]+1.0))*
              ninej(i.key[5],i.key[6],Li,0,k,k,i.key[5],o.key[6],Lo)
            for (f,active) in ((2,:a),(4,:b))
                iszero(weights[f]) || add(oi,ii,a*weights[f],eye(i.dim13),block(o.cluster24_key,i.cluster24_key,active))
            end
        end
    end
    DensityTensor(source,target,two_rank,X,Y,owners,parallel)
end
"""Reduced matrix elements <Ltarget||T_rank||Lsource>."""
function density_reduced(source::BlockLazySector,target::BlockLazySector;two_rank::Int,
                         flavour_weights=(1.0,1.0,1.0,1.0),parallel=false)
    lock(() -> _density_reduced(source,target,two_rank,flavour_weights,1.0,parallel),source.transition_sector.tower.build_lock)
end
"""Fixed-M component, q=Mtarget-Msource; includes the Wigner–Eckart CG/sqrt(2Ltarget+1)."""
function density_tensor(source::BlockLazySector,target::BlockLazySector;two_rank::Int,
                        flavour_weights=(1.0,1.0,1.0,1.0),
                        two_M_source::Int=source.two_L,two_M_target::Int=target.two_L,parallel=false)
    abs(two_M_source)<=source.two_L && iseven(source.two_L-two_M_source) || throw(ArgumentError("invalid source M"))
    abs(two_M_target)<=target.two_L && iseven(target.two_L-two_M_target) || throw(ArgumentError("invalid target M"))
    lock(source.transition_sector.tower.build_lock) do
        scale=cg(source.two_L,two_M_source,two_rank,two_M_target-two_M_source,target.two_L,two_M_target)/sqrt(target.two_L+1.0)
        _density_reduced(source,target,two_rank,flavour_weights,scale,parallel)
    end
end

"""Construct a reduced rectangular tensor from factor blocks.
Each block supplies out_group,in_group,coefficient,R13,R24; coefficient includes
all angular and fermionic phases. Block storage is shared read-only.
"""
function tensor_from_blocks(source::Union{BlockLazySector,TensorLayout},target::Union{BlockLazySector,TensorLayout},blocks;two_rank::Int,parallel=false)
    source.N==target.N || throw(ArgumentError("source and target N differ"))
    X=[zeros(g.dim24,g.dim13) for g in source.groups]
    Y=[zeros(g.dim24,g.dim13) for g in target.groups]
    owners=[Contraction[] for g in target.groups]
    scratch=[Dict{Tuple{Int,Int},Matrix{Float64}}() for g in target.groups]
    for b in blocks
        oi=b.out_group; ii=b.in_group
        o=target.groups[oi]; i=source.groups[ii]
        size(b.R13)==(o.dim13,i.dim13) && size(b.R24)==(o.dim24,i.dim24) || throw(DimensionMismatch("tensor block"))
        t=get!(() -> zeros(o.dim24,i.dim13),scratch[oi],(o.dim24,i.dim13))
        push!(owners[oi],Contraction(ii,Float64(b.coefficient),b.R24,b.R13,t))
    end
    DensityTensor(source,target,two_rank,X,Y,owners,parallel)
end
"""Couple reduced cluster RMEs: blocks additionally supply two_rank13,two_rank24.
Identity spectator RME must be sqrt(2J+1)*I. Fermionic routing phases belong in
block.coefficient; this function adds only the orbital Wigner 9j recoupling.
"""
function coupled_tensor(source::BlockLazySector,target::BlockLazySector,blocks;two_rank::Int,parallel=false)
    lock(source.transition_sector.tower.build_lock) do
        recoupled=NamedTuple[]
        for b in blocks
            i=source.groups[b.in_group]; o=target.groups[b.out_group]
            c=b.coefficient*sqrt((source.two_L+1.0)*(target.two_L+1.0)*(two_rank+1.0))*
              ninej(i.key[5],i.key[6],source.two_L,b.two_rank13,b.two_rank24,two_rank,o.key[5],o.key[6],target.two_L)
            abs(c)>1e-15 || continue
            push!(recoupled,(out_group=b.out_group,in_group=b.in_group,coefficient=c,R13=b.R13,R24=b.R24))
        end
        tensor_from_blocks(source,target,recoupled;two_rank,parallel)
    end
end

function Base.adjoint(A::DensityTensor)
    blocks=[(out_group=t.input,in_group=oi,coefficient=t.coefficient,
             R13=transpose(t.right),R24=transpose(t.left)) for (oi,ts) in enumerate(A.owners) for t in ts]
    tensor_from_blocks(A.target,A.source,blocks;two_rank=A.two_rank,parallel=A.parallel)
end
