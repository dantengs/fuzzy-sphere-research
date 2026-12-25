# Execution plans own all mutable buffers. Sharing a sector is safe after construction;
# concurrent calls must use separate actions. Output groups have unique writers.
struct Contraction
    input::Int
    coefficient::Float64
    left::Union{Matrix{Float64},Transpose{Float64,Matrix{Float64}}}
    right::Union{Matrix{Float64},Transpose{Float64,Matrix{Float64}}}
    scratch::Matrix{Float64}
end
# Largest-cost-first bins are constructed once, outside the hot action.
function action_bins(costs, count=Threads.nthreads())
    bins=[Int[] for _ in 1:min(count,length(costs))]
    loads=zeros(Float64,length(bins))
    for i in sortperm(costs;rev=true)
        b=argmin(loads); push!(bins[b],i); loads[b]+=costs[i]
    end
    bins
end
struct OwnerTile
    group::Int
    rows::UnitRange{Int}
end
struct BlockAction <: AbstractMatrix{Float64}
    sector::BlockLazySector
    inputs::Vector{Matrix{Float64}}
    outputs::Vector{Matrix{Float64}}
    owners::Vector{Vector{Contraction}}
    parallel::Bool
    tiles::Vector{OwnerTile}
    contractions::Vector{Vector{Int}}
    layouts::Vector{Vector{Int}}
end
Base.size(A::BlockAction)=(A.sector.dim,A.sector.dim)
LinearAlgebra.issymmetric(::BlockAction)=true
LinearAlgebra.ishermitian(::BlockAction)=true
function BlockAction(s,X,Y,owners,parallel::Bool)
    costs=[sum((2.0*size(t.left,1)*size(t.left,2)*size(t.right,2)+
                2.0*size(t.left,1)*size(t.right,2)*size(t.right,1) for t in ts);init=0.0)
           for ts in owners]
    # Avoid fragmenting the tiny BLAS calls in N4/N6; four tiles per worker
    # is a scheduling target, not extra scratch allocation.
    target=max(262144.0,sum(costs)/max(1,4*Threads.nthreads()))
    tiles=OwnerTile[]; tilecost=Float64[]
    for gi in eachindex(owners)
        nr=size(Y[gi],1)
        parts=parallel ? min(nr,max(1,ceil(Int,costs[gi]/target))) : 1
        for p in 1:parts
            rows=(fld((p-1)*nr,parts)+1):fld(p*nr,parts)
            push!(tiles,OwnerTile(gi,rows)); push!(tilecost,costs[gi]*length(rows)/max(1,nr))
        end
    end
    layoutcost=[sum(channel_size(s.channels[ci]) for (ci,_,_) in g.placements;init=0)
                for g in s.groups]
    BlockAction(s,X,Y,owners,parallel,tiles,action_bins(tilecost),action_bins(layoutcost))
end
function BlockAction(s::BlockLazySector,den::Real,pair::Real;parallel=false)
    X=[zeros(g.dim24,g.dim13) for g in s.groups]; Y=deepcopy(X)
    owners=[Contraction[] for g in s.groups]
    scratch=[Dict{Tuple{Int,Int},Matrix{Float64}}() for g in s.groups]
    function add(t,coef,reverse=false)
        iszero(coef) && return
        oi,ii=reverse ? (t.in_group,t.out_group) : (t.out_group,t.in_group)
        left=reverse ? transpose(t.R24) : t.R24
        right=reverse ? transpose(t.R13) : t.R13
        push!(owners[oi],Contraction(ii,Float64(coef*t.coefficient),left,right,
                                     get!(() -> zeros(size(left,1),size(right,2)),scratch[oi],(size(left,1),size(right,2)))))
    end
    for t in s.hden_tasks; add(t,den); end
    for t in s.hpair_base_tasks; add(t,pair); end
    for t in s.transfer_forward_tasks; add(t,pair); add(t,pair,true); end
    BlockAction(s,X,Y,owners,parallel)
end
gather!(A::BlockAction,x)=gather_layout!(A.inputs,A.sector,x)
function gather_layout!(matrices,sector,x,groups=eachindex(sector.groups))
    for gi in groups, (ci,r,c) in sector.groups[gi].placements
        ch=sector.channels[ci]; nr=m24(ch); nc=m13(ch)
        for j in 1:nc, i in 1:nr
            matrices[gi][r+i,c+j]=x[ch.offset+(j-1)*nr+i]
        end
    end
end
function contract_owner!(A,gi)
    Y=A.outputs[gi]; fill!(Y,0)
    for t in A.owners[gi]
        mul!(t.scratch,t.left,A.inputs[t.input])
        mul!(Y,t.scratch,transpose(t.right),t.coefficient,1.0)
    end
end
# Specialize the small tile views on concrete factor types before entering BLAS.
@noinline function contract_tile_term!(Y,work,left,right,input,coefficient,rows)
    scratch=view(work,rows,:)
    mul!(scratch,view(left,rows,:),input)
    mul!(Y,scratch,transpose(right),coefficient,1.0)
end
 # Tiles of one owner use disjoint rows of every shared scratch matrix.
function contract_tile!(A,tile::OwnerTile)
    gi=tile.group; rows=tile.rows
    length(rows)==size(A.outputs[gi],1) && return contract_owner!(A,gi)
    Y=view(A.outputs[gi],rows,:); fill!(Y,0)
    for t in A.owners[gi]
        contract_tile_term!(Y,t.scratch,t.left,t.right,A.inputs[t.input],t.coefficient,rows)
    end
end
function LinearAlgebra.mul!(y::AbstractVector{Float64},A::BlockAction,x::AbstractVector{Float64})
    length(x)==length(y)==size(A,1) || throw(DimensionMismatch())
    if A.parallel && Threads.nthreads()>1
        if A.sector.dim>=32768
            Threads.@threads :dynamic for b in eachindex(A.layouts)
                gather_layout!(A.inputs,A.sector,x,A.layouts[b])
            end
        else
            gather!(A,x)
        end
        Threads.@threads :dynamic for b in eachindex(A.contractions)
            for ti in A.contractions[b]; contract_tile!(A,A.tiles[ti]); end
        end
        if A.sector.dim>=32768
            Threads.@threads :dynamic for b in eachindex(A.layouts)
                scatter_layout!(y,A.sector,A.outputs,A.layouts[b])
            end
        else
            scatter_layout!(y,A.sector,A.outputs)
        end
    else
        gather!(A,x)
        for gi in eachindex(A.owners); contract_owner!(A,gi); end
        scatter_layout!(y,A.sector,A.outputs)
    end
    y
end
function scatter_layout!(y,sector,matrices,groups=eachindex(sector.groups))
    for gi in groups, (ci,r,c) in sector.groups[gi].placements
        ch=sector.channels[ci]; nr=m24(ch); nc=m13(ch)
        for j in 1:nc, i in 1:nr
            y[ch.offset+(j-1)*nr+i]=matrices[gi][r+i,c+j]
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
    orbit_bins::Vector{Vector{Int}}
    parallel_orbits::Bool
end
function CompactAction(A::BlockAction,U::OrbitIsometry)
    CompactAction(A,U,zeros(U.full_dimension),zeros(U.full_dimension),
                  [zeros(size(o.q,1)) for o in U.orbits],
                  action_bins([length(o.q)+size(o.q,1) for o in U.orbits]),
                  sum(length(o.q)+size(o.q,1) for o in U.orbits;init=0)>=32768)
end
Base.size(A::CompactAction)=(A.isometry.compact_dimension,A.isometry.compact_dimension)
LinearAlgebra.issymmetric(::CompactAction)=true
LinearAlgebra.ishermitian(::CompactAction)=true
function lift_orbit!(A,x,oi)
    o=A.isometry.orbits[oi]; b=A.buffers[oi]
    mul!(b,o.q,view(x,o.compact_range)); cursor=0
    for r in o.full_ranges
        copyto!(A.input,first(r),b,cursor+1,length(r)); cursor+=length(r)
    end
end
function restrict_orbit!(y,A,oi)
    o=A.isometry.orbits[oi]; b=A.buffers[oi]; cursor=0
    for r in o.full_ranges
        copyto!(b,cursor+1,A.output,first(r),length(r)); cursor+=length(r)
    end
    mul!(view(y,o.compact_range),transpose(o.q),b)
end
function LinearAlgebra.mul!(y::AbstractVector{Float64},A::CompactAction,x::AbstractVector{Float64})
    length(x)==length(y)==size(A,1) || throw(DimensionMismatch())
    if A.full.parallel && A.parallel_orbits && Threads.nthreads()>1
        Threads.@threads :dynamic for b in eachindex(A.orbit_bins)
            for oi in A.orbit_bins[b]; lift_orbit!(A,x,oi); end
        end
    else
        for oi in eachindex(A.buffers); lift_orbit!(A,x,oi); end
    end
    mul!(A.output,A.full,A.input)
    if A.full.parallel && A.parallel_orbits && Threads.nthreads()>1
        Threads.@threads :dynamic for b in eachindex(A.orbit_bins)
            for oi in A.orbit_bins[b]; restrict_orbit!(y,A,oi); end
        end
    else
        for oi in eachindex(A.buffers); restrict_orbit!(y,A,oi); end
    end
    y
end
Base.:*(A::CompactAction,x::AbstractVector{Float64})=mul!(zeros(size(A,1)),A,x)
"""Four flavours, Ne=2N, H(V0)=Hden+V0*Hpair; general exact L, optional selected charge-stabilizer projection."""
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
"""Read-only affine component; allocate contraction buffers only when applied."""
struct DQCPComponent <: AbstractMatrix{Float64}
    sector::BlockLazySector
    isometry::Union{Nothing,OrbitIsometry}
    den::Float64
    pair::Float64
    parallel::Bool
end
Base.size(A::DQCPComponent)=A.isometry===nothing ? (A.sector.dim,A.sector.dim) :
    (A.isometry.compact_dimension,A.isometry.compact_dimension)
function action_workspace(A::DQCPComponent)
    H=BlockAction(A.sector,A.den,A.pair;parallel=A.parallel)
    A.isometry===nothing ? H : CompactAction(H,A.isometry)
end
apply(A::DQCPComponent,X::AbstractMatrix)=apply(action_workspace(A),X)
apply(A::DQCPComponent,x::AbstractVector)=apply(action_workspace(A),x)
apply!(Y::AbstractMatrix,A::DQCPComponent,X::AbstractMatrix)=apply!(Y,action_workspace(A),X)
LinearAlgebra.mul!(y::AbstractVector{Float64},A::DQCPComponent,x::AbstractVector{Float64})=
    mul!(y,action_workspace(A),x)
Base.:*(A::DQCPComponent,x::AbstractVector)=apply(A,x)

"""Keep Hden/Hpair as read-only components; at(f,V0) owns the fused workspace."""
function affine_family(s::BlockLazySector;compact=false,parallel=false,isometry=nothing)
    U=compact ? (isometry===nothing ? compact_isometry(s) : isometry) : nothing
    terms=(DQCPComponent(s,U,1.0,0.0,parallel),DQCPComponent(s,U,0.0,1.0,parallel))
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





