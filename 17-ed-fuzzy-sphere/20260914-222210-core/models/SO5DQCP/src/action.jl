# Execution plans own all mutable buffers. Sharing a sector is safe after construction;
# concurrent calls must use separate actions. Output groups have unique writers.
struct Contraction
    input::Int
    coefficient::Float64
    left::Matrix{Float64}
    right::Matrix{Float64}
    scratch::Matrix{Float64}
end
struct BlockAction <: AbstractMatrix{Float64}
    sector::BlockLazySector
    inputs::Vector{Matrix{Float64}}
    outputs::Vector{Matrix{Float64}}
    owners::Vector{Vector{Contraction}}
    parallel::Bool
end
Base.size(A::BlockAction)=(A.sector.dim,A.sector.dim)
LinearAlgebra.issymmetric(::BlockAction)=true
LinearAlgebra.ishermitian(::BlockAction)=true
function BlockAction(s::BlockLazySector,den::Real,pair::Real;parallel=false)
    X=[zeros(g.dim24,g.dim13) for g in s.groups]; Y=deepcopy(X)
    owners=[Contraction[] for g in s.groups]
    scratch=[Dict{Tuple{Int,Int},Matrix{Float64}}() for g in s.groups]
    function add(t,coef,reverse=false)
        iszero(coef) && return
        oi,ii=reverse ? (t.in_group,t.out_group) : (t.out_group,t.in_group)
        left=reverse ? Matrix(t.R24') : t.R24
        right=reverse ? Matrix(t.R13') : t.R13
        push!(owners[oi],Contraction(ii,Float64(coef*t.coefficient),left,right,
                                     get!(() -> zeros(size(left,1),size(right,2)),scratch[oi],(size(left,1),size(right,2)))))
    end
    for t in s.hden_tasks; add(t,den); end
    for t in s.hpair_base_tasks; add(t,pair); end
    for t in s.transfer_forward_tasks; add(t,pair); add(t,pair,true); end
    BlockAction(s,X,Y,owners,parallel)
end
function gather!(A::BlockAction,x)
    for (gi,g) in enumerate(A.sector.groups), (ci,r,c) in g.placements
        ch=A.sector.channels[ci]; nr=m24(ch); nc=m13(ch)
        for j in 1:nc, i in 1:nr
            A.inputs[gi][r+i,c+j]=x[ch.offset+(j-1)*nr+i]
        end
    end
end
function contract_owner!(A::BlockAction,gi)
    Y=A.outputs[gi]; fill!(Y,0)
    for t in A.owners[gi]
        mul!(t.scratch,t.left,A.inputs[t.input])
        mul!(Y,t.scratch,transpose(t.right),t.coefficient,1.0)
    end
end
function LinearAlgebra.mul!(y::AbstractVector{Float64},A::BlockAction,x::AbstractVector{Float64})
    length(x)==length(y)==size(A,1) || throw(DimensionMismatch())
    gather!(A,x)
    if A.parallel && Threads.nthreads()>1
        Threads.@threads :dynamic for gi in eachindex(A.owners)
            contract_owner!(A,gi)
        end
    else
        for gi in eachindex(A.owners); contract_owner!(A,gi); end
    end
    for (gi,g) in enumerate(A.sector.groups), (ci,r,c) in g.placements
        ch=A.sector.channels[ci]; nr=m24(ch); nc=m13(ch)
        for j in 1:nc, i in 1:nr
            y[ch.offset+(j-1)*nr+i]=A.outputs[gi][r+i,c+j]
        end
    end
    y
end
Base.:*(A::BlockAction,x::AbstractVector{Float64})=mul!(zeros(size(A,1)),A,x)

struct CompactAction <: AbstractMatrix{Float64}
    full::BlockAction
    isometry::OrbitIsometry
    input::Vector{Float64}
    output::Vector{Float64}
    buffers::Vector{Vector{Float64}}
end
function CompactAction(A::BlockAction,U::OrbitIsometry)
    CompactAction(A,U,zeros(U.full_dimension),zeros(U.full_dimension),
                  [zeros(size(o.q,1)) for o in U.orbits])
end
Base.size(A::CompactAction)=(A.isometry.compact_dimension,A.isometry.compact_dimension)
LinearAlgebra.issymmetric(::CompactAction)=true
LinearAlgebra.ishermitian(::CompactAction)=true
function LinearAlgebra.mul!(y::AbstractVector{Float64},A::CompactAction,x::AbstractVector{Float64})
    length(x)==length(y)==size(A,1) || throw(DimensionMismatch())
    for (o,b) in zip(A.isometry.orbits,A.buffers)
        mul!(b,o.q,view(x,o.compact_range)); cursor=0
        for r in o.full_ranges
            copyto!(A.input,first(r),b,cursor+1,length(r)); cursor+=length(r)
        end
    end
    mul!(A.output,A.full,A.input)
    for (o,b) in zip(A.isometry.orbits,A.buffers)
        cursor=0
        for r in o.full_ranges
            copyto!(b,cursor+1,A.output,first(r),length(r)); cursor+=length(r)
        end
        mul!(view(y,o.compact_range),transpose(o.q),b)
    end
    y
end
Base.:*(A::CompactAction,x::AbstractVector{Float64})=mul!(zeros(size(A,1)),A,x)
"""Four flavours, Ne=2N, H(V0)=Hden+V0*Hpair; L=0, optional C+ W+++ projection."""
function hamiltonian(s::BlockLazySector,V0::Real;compact=false,parallel=false,isometry=nothing)
    A=BlockAction(s,1.0,V0;parallel)
    compact ? CompactAction(A,isometry===nothing ? compact_isometry(s) : isometry) : A
end

struct DQCPFamily{T,U,F}
    sector::BlockLazySector
    isometry::U
    terms::T
    coefficients::F
    parallel::Bool
end
"""Prepare Hden/Hpair once; at(f,V0) fuses their contraction and layout traversals."""
function affine_family(s::BlockLazySector;compact=false,parallel=false)
    U=compact ? compact_isometry(s) : nothing
    d=BlockAction(s,1,0;parallel); p=BlockAction(s,0,1;parallel)
    terms=compact ? (CompactAction(d,U),CompactAction(p,U)) : (d,p)
    DQCPFamily(s,U,terms,V0->(1.0,Float64(V0)),parallel)
end
function at(f::DQCPFamily,V0)
    hamiltonian(f.sector,V0;compact=f.isometry!==nothing,parallel=f.parallel,isometry=f.isometry)
end
function action_workspace(A::BlockAction)
    buffers=IdDict{Matrix{Float64},Matrix{Float64}}()
    BlockAction(A.sector,[zeros(size(x)) for x in A.inputs],[similar(y) for y in A.outputs],
      [[Contraction(t.input,t.coefficient,t.left,t.right,get!(() -> similar(t.scratch),buffers,t.scratch)) for t in ts] for ts in A.owners],A.parallel)
end
action_workspace(A::CompactAction)=CompactAction(action_workspace(A.full),A.isometry)



