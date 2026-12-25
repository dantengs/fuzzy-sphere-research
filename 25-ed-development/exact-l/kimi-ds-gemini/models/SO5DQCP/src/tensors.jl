"""Rectangular neutral one-body tensor; rows target, columns source.
Orbital convention: CG(j m1,j -m2|k q)(-1)^(j+m2), matching t_terms.
"""
struct DensityTensor <: AbstractMatrix{Float64}
    source::BlockLazySector
    target::BlockLazySector
    two_rank::Int
    inputs::Vector{Matrix{Float64}}
    outputs::Vector{Matrix{Float64}}
    owners::Vector{Vector{Contraction}}
    parallel::Bool
end

"""Scratch-free owner factor used while assembling density tensors."""
struct DensityContractionFactor
    input::Int
    coefficient::Float64
    left::Matrix{Float64}
    right::Matrix{Float64}
end

Base.size(A::DensityTensor)=(A.target.dim,A.source.dim)
function LinearAlgebra.mul!(y::AbstractVector{Float64},A::DensityTensor,x::AbstractVector{Float64})
    length(x)==A.source.dim && length(y)==A.target.dim || throw(DimensionMismatch())
    gather_layout!(A.inputs,A.source,x)
    if A.parallel && Threads.nthreads()>1
        Threads.@threads :dynamic for gi in eachindex(A.owners)
            contract_owner!(A,gi)
        end
    else
        for gi in eachindex(A.owners); contract_owner!(A,gi); end
    end
    scatter_layout!(y,A.target,A.outputs)
end
Base.:*(A::DensityTensor,x::AbstractVector{Float64})=mul!(zeros(size(A,1)),A,x)
function action_workspace(A::DensityTensor)
    buffers=IdDict{Matrix{Float64},Matrix{Float64}}()
    DensityTensor(A.source,A.target,A.two_rank,[zeros(size(x)) for x in A.inputs],
      [similar(y) for y in A.outputs],
      [[Contraction(t.input,t.coefficient,t.left,t.right,get!(() -> similar(t.scratch),buffers,t.scratch)) for t in ts] for ts in A.owners],A.parallel)
end
function _density_tensor_from_factors(source,target,two_rank,factor_owners,parallel)
    inputs=[zeros(g.dim24,g.dim13) for g in source.groups]
    outputs=[zeros(g.dim24,g.dim13) for g in target.groups]
    owners=[Contraction[] for g in target.groups]
    scratch=[Dict{Tuple{Int,Int},Matrix{Float64}}() for g in target.groups]
    for oi in eachindex(factor_owners), factor in factor_owners[oi]
        dims=(size(factor.left,1),size(factor.right,2))
        tmp=get!(scratch[oi],dims) do
            zeros(Float64,dims...)
        end
        push!(owners[oi],Contraction(factor.input,factor.coefficient,
            factor.left,factor.right,tmp))
    end
    DensityTensor(source,target,two_rank,inputs,outputs,owners,parallel)
end

function _density_tensor_factors_from_blocks(source,target,blocks)
    source.N==target.N || throw(ArgumentError("source and target N differ"))
    owners=[DensityContractionFactor[] for g in target.groups]
    for b in blocks
        oi=b.out_group; ii=b.in_group
        o=target.groups[oi]; i=source.groups[ii]
        size(b.R13)==(o.dim13,i.dim13) && size(b.R24)==(o.dim24,i.dim24) ||
            throw(DimensionMismatch("tensor block"))
        push!(owners[oi],DensityContractionFactor(ii,Float64(b.coefficient),
            b.R24,b.R13))
    end
    owners
end

function _density_reduced_factors(source,target,two_rank,weights,scale)
    source.N==target.N || throw(ArgumentError("source and target must share N"))
    (source.q1,source.q2)==(target.q1,target.q2) || throw(ArgumentError("diagonal flavour density preserves both charges"))
    length(weights)==4 || throw(ArgumentError("four flavour weights are required"))
    all(isreal,weights) || throw(ArgumentError("this real action requires real flavour weights"))
    0<=two_rank<=2(source.N-1) && iseven(two_rank) || throw(ArgumentError("invalid doubled one-body tensor rank"))
    owners=[DensityContractionFactor[] for g in target.groups]
    triangle(source.two_L,two_rank,target.two_L) && !iszero(scale) || return owners
    sl=build_cluster_layouts(source.channels); tl=build_cluster_layouts(target.channels)
    cache=Dict{Any,Matrix{Float64}}()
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
        push!(owners[oi],DensityContractionFactor(ii,Float64(coefficient),R24,R13))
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
    owners
end

function _density_reduced(source,target,two_rank,weights,scale,parallel)
    factors=_density_reduced_factors(source,target,two_rank,weights,scale)
    _density_tensor_from_factors(source,target,two_rank,factors,parallel)
end
"""Reduced matrix elements <Ltarget||T_rank||Lsource>."""
function density_reduced(source::BlockLazySector,target::BlockLazySector;two_rank::Int,
                         flavour_weights=(1.0,1.0,1.0,1.0),parallel=false)
    lock(() -> _density_reduced(source,target,two_rank,flavour_weights,1.0,parallel),BUILD_LOCK)
end
"""Fixed-M component, q=Mtarget-Msource; includes the Wigner–Eckart CG/sqrt(2Ltarget+1)."""
function density_tensor(source::BlockLazySector,target::BlockLazySector;two_rank::Int,
                        flavour_weights=(1.0,1.0,1.0,1.0),
                        two_M_source::Int=source.two_L,two_M_target::Int=target.two_L,parallel=false)
    abs(two_M_source)<=source.two_L && iseven(source.two_L-two_M_source) || throw(ArgumentError("invalid source M"))
    abs(two_M_target)<=target.two_L && iseven(target.two_L-two_M_target) || throw(ArgumentError("invalid target M"))
    lock(BUILD_LOCK) do
        scale=cg(source.two_L,two_M_source,two_rank,two_M_target-two_M_source,target.two_L,two_M_target)/sqrt(target.two_L+1.0)
        _density_reduced(source,target,two_rank,flavour_weights,scale,parallel)
    end
end

"""Construct a reduced rectangular tensor from factor blocks.
Each block supplies out_group,in_group,coefficient,R13,R24; coefficient includes
all angular and fermionic phases. Block storage is shared read-only.
"""
function tensor_from_blocks(source::BlockLazySector,target::BlockLazySector,blocks;two_rank::Int,parallel=false)
    factors=_density_tensor_factors_from_blocks(source,target,blocks)
    _density_tensor_from_factors(source,target,two_rank,factors,parallel)
end
"""Couple reduced cluster RMEs: blocks additionally supply two_rank13,two_rank24.
Identity spectator RME must be sqrt(2J+1)*I. Fermionic routing phases belong in
block.coefficient; this function adds only the orbital Wigner 9j recoupling.
"""
function coupled_tensor(source::BlockLazySector,target::BlockLazySector,blocks;two_rank::Int,parallel=false)
    lock(BUILD_LOCK) do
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
             R13=Matrix(t.right'),R24=Matrix(t.left')) for (oi,ts) in enumerate(A.owners) for t in ts]
    tensor_from_blocks(A.target,A.source,blocks;two_rank=A.two_rank,parallel=A.parallel)
end
